"""Certify the seven-run bound when some moving run is a singleton."""

import argparse
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from typing import NamedTuple

from verify_five_run_steps import replay
from verify_six_long_runs import compositions, layout, shapes
from verify_twentyone_adjacent_layers import build
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_growth import all_cut_bounds, envelope, inflated_permutation, inflate_word
from wrapped4_runs import gather, sorting_word

PROJECT = Path(__file__).resolve().parent
NAMES = {1: 'one', 2: 'two', 3: 'three'}
# Moving shapes, uniform and support exclusions, normalized comparisons, local-route residuals,
# residuals above defect five, balanced endpoints, physical endpoints.
CENSUS = {
    1: (882954, 0, 0, 19990264, 3690, 3690, 18110, 6278),
    2: (2271686, 2078656, 572, 33312160, 5020, 4408, 34758, 6728),
    3: (4635, 2689, 123, 2483812, 3036, 2668, 28236, 4886),
}
DIGESTS = {
    1: '2d577b716f1cff213d19deebf48be3e2ce58ac6609bd729e36072f094b61ee80',
    2: '952c77cee0ee2ceba9ae052165c510aeb6a2bb7ef40eb657b6ea925b91338b96',
    3: '080c78ec48646ae41fa1dd8ccbc6e160a05ad03edae8091577b3819e55c30361',
}


class Chart(NamedTuple):
    order: tuple
    seams: tuple
    defect: int
    selected: int
    pieces: tuple


def parse(row):
    fixed, defect, moved, *raw = map(int, row.split())
    assert len(raw) == moved + 2*fixed + 2
    order = tuple(raw[:moved])
    seams = tuple(raw[moved:moved+fixed])
    assert seams[-1] == moved and tuple(sorted(set(seams))) == seams
    assert sorted(order) == list(range(moved)) and all(i != site for i, site in enumerate(order))
    return Chart(order, seams, defect, raw[moved+fixed], tuple(raw[moved+fixed+1:]))


def line(chart):
    p, seams, q, colored, widths = chart
    return ' '.join(map(str, (len(seams), q, len(p), *p, *seams, colored, *widths)))


@lru_cache(None)
def interior_fixed_blocks(order, seams):
    """Name the six source runs preceding the donor, including the interior fixed runs."""
    start = name = 0
    ids = []
    while start < len(order):
        end = start + 1
        while (end < len(order) and order[end] == order[end-1]+1
               and end not in seams and order[end] not in seams):
            end += 1
        name += 1
        if end in seams[:-1]:
            ids.append(name)
            name += 1
        start = end
    assert name == 6 and len(ids) == len(seams)-1
    return tuple(ids)


def colors(chart):
    ids = interior_fixed_blocks(chart.order, chart.seams)
    assert chart.selected & ~sum(1 << i for i in ids) == 0
    return tuple(bool(chart.selected & (1 << i)) for i in ids) + (True, False)


@lru_cache(None)
def distributions(can_grow, triples):
    if not can_grow:
        return ((),) if triples == 0 else ()
    counts = range(triples+1) if can_grow[0] else (0,)
    return tuple((first, *rest) for first in counts
                 for rest in distributions(can_grow[1:], triples-first))


def balanced_endpoints(chart, maximum_excess):
    """Keep each stopped result of deleting one triple of each color while n exceeds 20."""
    p, seams, q, _, base = chart
    selected = colors(chart)
    left = tuple(w >= 2 and bit for w, bit in zip(base, selected))
    right = tuple(w >= 2 and not bit for w, bit in zip(base, selected))
    size = len(p) + sum(base)
    width = sum(i < v for i, v in enumerate(p)) + sum(w for w, bit in zip(base, selected) if bit)
    imbalance = 2*width-size
    # At n>20 at least one retained triple count is zero. A violation has |2b-n| <= 17.
    limit = max(0, 20-size, 17+abs(imbalance))//3
    for lower, upper in product(range(limit+1), repeat=2):
        n = size + 3*(lower+upper)
        if n < 15 or (n <= 20 and not (any(left) and any(right))) or (n > 20 and lower and upper):
            continue
        b = width+3*lower
        if q + (2*b-n)**2//4 + 4 >= maximum_excess:
            continue
        for plus in distributions(left, lower):
            for minus in distributions(right, upper):
                pieces = tuple(x+3*(a+d) for x, a, d in zip(base, plus, minus))
                if max(pieces[:-2], default=0) > sum(pieces[-2:]) and max(base[-2:]) < 2:
                    continue
                yield chart._replace(pieces=pieces)


def verify_word(chart, word):
    p, seams, q, _, pieces = chart
    selected = colors(chart)
    fixed = len(seams)
    gaps = (*pieces[:-2], sum(pieces[-2:]))
    quota = sum(w for w, bit in zip(pieces, selected) if bit)
    board, b, cuts = layout(p, seams, gaps, quota)
    n = len(board)
    assert n >= 15 and 3*len(word) <= n*n//4+4
    assert sum(board[(i+1)%n] != (v+1)%n for i, v in enumerate(board)) == 7
    relative = [(v-b)%n for v in board]
    assert q == (sum(abs(v-i) for i,v in enumerate(relative))
                 - sum(u > v for i,u in enumerate(relative) for v in relative[i+1:]))
    replay(board, word)
    bounds = all_cut_bounds(envelope(n, word))
    left = [next((c for c in gap if bounds[c][1] <= c+b), None) for gap in cuts]
    right = [next((c for c in gap if bounds[c][0] >= c+b-n), None) for gap in cuts]
    pairs = {(min(i,fixed-1), min(j,fixed-1))
             for i,(w,take) in enumerate(zip(pieces, selected)) if w >= 2 and take
             for j,(v,other) in enumerate(zip(pieces, selected)) if v >= 2 and not other}
    if not pairs:
        return 0, 0
    packets = []
    enlarged = list(gaps)
    # Combine every possible restoration, and repeat one pair at the same pair of cuts.
    ordered = sorted(pairs)
    for i, j in [*ordered, ordered[0]]:
        if left[i] is None or right[j] is None:
            i, j = j, i
        assert left[i] is not None and right[j] is not None
        packets.extend(((left[i], 1), (right[j], -1)))
        enlarged[i] += 3
        enlarged[j] += 3
    expected, new_b, _ = layout(p, seams, enlarged, quota+3*(len(ordered)+1))
    actual = inflated_permutation(board, b, packets)
    size = len(actual)
    assert size == len(expected) and size-n == 2*(new_b-b)
    assert any(all((expected[(i+t)%size]-t)%size == v for i,v in enumerate(actual))
               for t in range(size))
    moves = inflate_word(n, b, word, packets)
    assert 3*(len(moves)-len(word)) == new_b*(size-new_b)-b*(n-b)
    assert 3*len(moves) <= size*size//4+4
    replay(actual, moves)
    return 1, len(moves)


def verify(fixed, generator, packet):
    bank = PROJECT / f'seven_mobile_{NAMES[fixed]}_words.txt.gz'
    assert sha256(bank.read_bytes()).hexdigest() == DIGESTS[fixed]
    saved = {}
    with gzip.open(bank, 'rt') as stream:
        for row in stream:
            index, length, *moves = map(int, row.split())
            assert index not in saved and length == len(moves)
            saved[index] = moves
    command = [str(generator)] if fixed == 1 else [str(generator), str(fixed), '79', 'moving-singleton']
    with subprocess.Popen(command, stdout=subprocess.PIPE) as orders:
        run = subprocess.run([str(packet), 'normalized'], stdin=orders.stdout,
                             capture_output=True, text=True, check=True)
        orders.stdout.close()
        assert orders.wait() == 0
    stats = run.stderr.split()
    census = dict(zip(stats[::2], map(int,stats[1::2])))
    assert census['priced'] == sum(census[k] for k in ('direct','normal','common','residual'))
    expected = CENSUS[fixed]
    assert tuple(census[k] for k in ('shapes','uniform','support','priced','residual')) == expected[:5]
    normalized = {}
    for row in run.stdout.splitlines():
        excess, data = row.split(maxsplit=1)
        chart = parse(data)
        assert chart not in normalized
        normalized[chart] = int(excess)
    assert len(normalized) == expected[4]
    remaining = [(chart, excess) for chart, excess in normalized.items() if chart.defect > 5]
    assert len(remaining) == expected[5]
    balanced = sorted({c for chart, excess in remaining for c in balanced_endpoints(chart, excess)})
    assert len(balanced) == expected[6]
    exact = subprocess.run([str(packet), 'balanced'], input=''.join(line(c)+'\n' for c in balanced),
                           capture_output=True, text=True, check=True)
    physical = [parse(row) for row in exact.stdout.splitlines()]
    assert len(physical) == len(set(physical)) == expected[7] and set(physical) <= set(balanced)
    assert set(saved) <= set(range(len(physical)))
    seed_turns = grown = grown_turns = 0
    for index, chart in enumerate(physical):
        if index in saved:
            word = saved[index]
        else:
            g = (*chart.pieces[:-2], sum(chart.pieces[-2:]))
            quota = sum(w for w, bit in zip(chart.pieces, colors(chart)) if bit)
            board, _, _ = layout(chart.order, chart.seams, g, quota)
            word, _ = sorting_word(board)
        count, turns = verify_word(chart, word)
        seed_turns += len(word)
        grown += count
        grown_turns += turns
    print('Fixed runs',fixed,run.stderr.strip(),flush=True)
    print(exact.stderr.strip(),'saved words',len(saved),'seed turns',seed_turns,
          'enlarged words',grown,'enlarged turns',grown_turns,flush=True)


def rectangle_excess(a, b):
    residue = a*b%3
    return 2*residue + 6*(min(a,b)==1 and residue!=0) + 6*(a*b==1)


def small_census(program, fixed):
    if fixed > 1:
        result = subprocess.check_output([str(program), str(fixed), '6', 'moving-singleton'],text=True)
        found = {}
        for row in result.splitlines():
            f, q, m, *v = map(int,row.split())
            assert f == fixed
            found[tuple(v[:m]),tuple(v[m:])] = q
        expected = {}
        for (order,seams),q in shapes(1,0,6,7,(fixed,)).items():
            p,_,_ = layout(order,seams,(3,)*fixed,0)
            starts = [i for i,v in enumerate(p) if v != (p[i-1]+1)%len(p)]
            if any((i+1)%len(p) in starts for i in starts):
                expected[order,seams] = q
        assert found == expected and expected
        return
    # With m>12 and q<=10, (656) forces exactly thirteen moving sites.
    blocks = tuple(range(6))
    targets = [o for o in permutations(blocks) if o[0] != 0 and o[-1] != 5
               and all(b != a+1 for a,b in zip(o,o[1:]))]
    expected = set()
    for w in compositions(13,6,1):
        if 1 not in w:
            continue
        src = tuple(sum(w[:i]) for i in blocks)
        for order in targets:
            head = 0
            dest = [0]*6
            for i in order:
                dest[i] = head
                head += w[i]
            if any(i == j for i,j in zip(src,dest)):
                continue
            q = sum(v*abs(i-j) for v,i,j in zip(w,src,dest))
            q -= sum(w[i]*w[j] for i in blocks for j in blocks[:i] if dest[i] < dest[j])
            if q > 10:
                continue
            lower = {i for i in blocks if dest[i] > src[i]}
            def residue_price(c, d, last):
                widths = (*w, *((d,c) if last else (c,d)))
                selected = lower | {6+last}
                source, target = (*blocks,6,7), (*order,6,7)
                front = gather(source,[i for i in target if i in selected],widths)
                back = gather(target,[i for i in source if i not in selected],widths)
                return sum(rectangle_excess(a,b) for _,a,b in front+back)
            if any(min(residue_price(c,d,0),residue_price(c,d,1)) > q+4
                   for c,d in product(range(5),repeat=2) if c or d):
                p = tuple(dest[i]+j for i in blocks for j in range(w[i]))
                expected.add((q,p))
    run = subprocess.run([str(program),'--through-ten'],capture_output=True,text=True,check=True)
    found = set()
    for row in run.stdout.splitlines():
        f,q,m,*values = map(int,row.split())
        assert f == 1 and m == values[-1] == 13
        found.add((q,tuple(values[:-1])))
    assert found == expected and len(found) == 282


def check_donor():
    cost = rectangle_excess
    def charge(p,v,c,d):
        return min(cost(c,v)+cost(d,p+c),cost(c,v+d)+cost(d,p))
    table = [[max(charge(p,v,c,d) for c,d in product(range(5),repeat=2) if c or d)
              for v in range(1,5)] for p in range(1,5)]
    assert table == [[24,14,14,18],[14,10,10,12],[14,10,8,10],[18,12,10,18]]
    def kind(w):
        return w if w < 2 else 2+(w-2)%3
    for p,v in product(range(1,14),repeat=2):
        for c,d in product(range(13),repeat=2):
            assert charge(p,v,c,d) == charge(kind(p),kind(v),kind(c),kind(d))
    for n in range(9,102):
        b = n//2
        board, actual, _ = layout((1,0,3,2), (1,2,4), (1,1,n-6), b-2)
        assert actual == b and sum(outgoing_counts(minimum_lift(board))) == n*n//4-2
        assert sum(board[(i+1)%n] != (v+1)%n for i,v in enumerate(board)) == 7


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixed', type=int, choices=NAMES)
    args = parser.parse_args()
    check_donor()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        packets = work/'packet-routes'
        build(PROJECT/'verify_seven_mobile_routes.cpp',packets)
        for fixed in ([args.fixed] if args.fixed else sorted(CENSUS)):
            generator = work/f'moving-orders-{fixed}'
            source = 'verify_seven_single_donor.cpp' if fixed == 1 else 'verify_seven_long_runs.cpp'
            build(PROJECT/source,generator)
            small_census(generator,fixed)
            verify(fixed,generator,packets)
