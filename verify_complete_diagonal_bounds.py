"""Reproduce the physical depth bounds, circular interval identity and toroidal queens cap."""
import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import permutations
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_fixed_label_bound import q_value
from wrapped4_layers import packed_offset_layers

ROOT = Path(__file__).resolve().parent
TABLES = (
    ('agy_branch/bit_cost_w8.bin.gz', 'a3a5653b35e319ca721a9f43237534377fe54461ecf7590fab6b237dbf23ba0c'),
    ('stable_one_guard_prices.bin.gz', '3303c3433258b5d951af130babcb5fecd38a394e952a576c6528fe77be3f0280'),
    ('agy_branch/two_guard_w8_claims4.bin.gz', '53388579e660162adc234aaef2049bf39221ada7dc233bda74c46a13b0ee98ed'),
)
ZERO = (0,14,14,14,14,14,14,16,20,28,28,28,28,30,30,32,36,42,42,42,44,44,46,48,52,56,56)
ONE = (0,14,12,12,10,10,12,14,16,18,18,18,20,22,22,24,24,26,28,28,30,30,32,34,34,36,36)
NODES25 = (25,556,6539,55678,277073,1049758,3007566,6684556,12077809,20909135,38161229)


def build(name, tmp):
    exe = tmp / name
    subprocess.run([os.environ.get('CXX','c++'), '-std=c++17', '-O3', ROOT/(name+'.cpp'), '-o', exe],
                   check=True)
    return exe


def native_args(tmp):
    paths = []
    for i, (name, expected) in enumerate(TABLES):
        values = gzip.decompress((ROOT/name).read_bytes())
        assert sha256(values).hexdigest() == expected
        path = tmp/f'guard{i}.bin'
        path.write_bytes(values)
        paths.append(path)
    return [build('verify_stable_depth_bounds', tmp), *paths]


def rebuild_one_guard(line, tmp):
    digest = sha256()
    with line.open('rb') as src:
        for chunk in iter(lambda: src.read(4<<20), b''):
            digest.update(chunk)
    assert digest.hexdigest() == '846153dea0580f0c4f3f011a0d67a366e3a0af015542415fd690d4937f0a9799'
    output = subprocess.check_output([build('verify_stable_placement_paths', tmp), '1', line.resolve()],
                                     text=True, cwd=ROOT)
    values = bytearray()
    for row in output.splitlines():
        k, code, mask, value = map(int, row.split())
        assert len(values) == sum(4*3**i for i in range(1,k))+4*code+mask
        values.append(value)
    assert bytes(values) == gzip.decompress((ROOT/TABLES[1][0]).read_bytes())
    print('Regenerated all', len(values), 'one-guard prices from the physical line table.', flush=True)


def check_depths(args):
    result = subprocess.check_output([*args, '26'], text=True).splitlines()
    assert result == [f'Guard {g} length {s} excess {row[s]}'
                      for g, row in enumerate((ZERO, ONE)) for s in range(1,27)]
    # A literal rightward extraction checks the meaning of each comparison and the tail.
    count = 0
    for order in permutations(range(7)):
        for k in range(1,8):
            marks = order[:k]
            remaining = list(range(7))
            depths = []
            for mark in marks:
                i = remaining.index(mark)
                depths.append(len(remaining)-i-1)
                remaining.pop(i)
            assert min(depths) == 6-max(marks)
            assert all((a>b) == (x<=y) for a,b,x,y in zip(marks, marks[1:], depths, depths[1:]))
            count += 1
    print('Two finite physical bounds through length 26, with', count, 'literal extraction controls.', flush=True)


def cutoff21():
    lowest = [110, 110]
    covered = [0, 0]
    adjacent_layers = [0, 0]
    possible_widths = set()
    for b, loss, counts in packed_offset_layers(21,110):
        for q, count in enumerate(counts):
            if not count:
                continue
            d = 110-loss-q
            sign = d%2
            upper = (d+ONE[b]+ZERO[20-b])//3
            upper -= (upper-sign)%2
            if upper <= 38-sign or q <= 5:
                covered[sign] += count
            else:
                lowest[sign] = min(lowest[sign],d)
                possible_widths.add(b)
            if (68 <= d <= 72 and not sign) or (63 <= d <= 69 and sign):
                adjacent_layers[sign] += count
    assert lowest == [74,71] and possible_widths == set(range(6,16))
    assert covered == [17146671735263459322,13424533384877146051]
    assert adjacent_layers == [7809186860188438311,8466961513127243046]
    print('21-site minimum adjacent distances for escape, even and odd:', lowest,
          'canonical widths', sorted(possible_widths), flush=True)


def reflected(f):
    n = len(f)
    p = [None]*n
    for r, x in enumerate(f):
        p[x] = (-x-r)%n
    return p


def normal_orbit(f):
    n = len(f)
    inverse = tuple((f[-r%n]-r)%n for r in range(n))
    return {tuple((v[(r+t)%n]-v[t])%n for r in range(n))
            for v in (f,inverse) for t in range(n)}


def arc_identity(f):
    n = len(f)
    h = n//2
    v = [(-x)%n for x in reflected(f)]
    cuts = [0]*n
    degrees = [0]*n
    for r in range(n):
        for d in range(1,h+1):
            s = (r+d)%n
            if 0 < (f[r]-f[s])%n < d:
                degrees[r] += 1
                degrees[s] -= 1
                for j in range(n-2*d):
                    cuts[(j-2*r)%n] += 1
    assert not any(degrees) and len(set(cuts)) == 1
    a = h*(h+1)//2
    for phase in range(n):
        # Count the affine inversions of the minimum centered lift directly.
        disp = [((v[i]+phase-i+h)%n)-h for i in range(n)]
        inv = sum(abs((j+disp[j]-i-disp[i])//n) for i in range(n) for j in range(i+1,n))
        assert sum(disp) == 0 and inv == a+cuts[2*phase%n]
        assert inv == 2*a-q_value([(x+phase)%n for x in v])
    return cuts[0]


def read_maps(exe, n, cap):
    layers = defaultdict(set)
    steps = []
    for row in subprocess.check_output([exe, str(n), str(cap)], text=True).splitlines():
        words = row.split()
        if words[0] == 'Step':
            assert words[2] == 'nodes' and words[4] == 'counts' and int(words[1]) == len(steps)+1
            steps.append((int(words[3]), tuple(map(int,words[5:]))))
            continue
        assert words[0] == 'Map'
        step, e = map(int,words[1:3])
        f = tuple(map(int,words[3:]))
        assert len(f) == n and f[:2] == (0,step) and arc_identity(f) == e <= cap
        assert len({(2*x+r)%n for r,x in enumerate(f)}) == n
        layers[e].update(normal_orbit(f))
    assert len(steps) == n//2-1
    return layers, steps


def controls(exe):
    count = 0
    for n in (3,5,7,9):
        for tail in permutations(range(1,n)):
            f = (0,)+tail
            if len(set(reflected(f))) == n:
                arc_identity(f)
                count += 1
    print('Arc identity for all', count, 'normalized complete differences through nine sites.', flush=True)
    for n in (5,7,11,13):
        cap = min(4, n//2)
        exact = defaultdict(set)
        f = [0]*n
        def visit(r, sources, targets, diagonals):
            if r == n:
                e = n//2*(n//2+1)//2 - q_value([(-x)%n for x in reflected(f)])
                if e <= cap:
                    exact[e].add(tuple(f))
                return
            for x in range(n):
                a, b, c = 1<<x, 1<<((x+r)%n), 1<<((2*x+r)%n)
                if not (sources&a or targets&b or diagonals&c):
                    f[r] = x
                    visit(r+1,sources|a,targets|b,diagonals|c)
        visit(1,1,1,1)
        result, _ = read_maps(exe,n,cap)
        assert result == exact
        print('All normalized low-excess queens at', n, 'match the independent placement search.', flush=True)


def lists(p):
    n, b = len(p), len(p)//2
    cut = next(i for i,x in enumerate(p) if (x-i)%n == b)
    sigma = [(p[(i+cut)%n]-cut-b)%n for i in range(n)]
    positive = sorted(x for i,x in enumerate(sigma) if x>i)
    other = [x for i,x in enumerate(sigma) if x<=i]
    assert len(positive) == b and other[0] == 0
    def extract(layout, requests):
        layout = list(layout)
        ds = []
        for x in requests:
            i = layout.index(x)
            ds.append(i)
            layout.pop(i)
        return ds
    return extract(sigma,positive), extract(range(n),other)[1:]


def measured_bounds(args, boards):
    data = []
    signatures = []
    for a, p in boards:
        first, second = lists(p)
        assert min(first) >= 1
        d = sum(first)+sum(second)
        assert d == len(p)**2//4-q_value(p)
        signatures.append((a,d))
        for v in (first,second):
            data.append(' '.join(map(str,[len(v),*v])))
    result = subprocess.check_output([*args,'probe'],input='\n'.join(data)+'\n',text=True)
    values = list(map(int,result.split()))
    assert len(values) == len(data)
    hist = defaultdict(Counter)
    for i,(a,d) in enumerate(signatures):
        triple = d+sum(values[2*i:2*i+2])
        assert triple%3 == 0 and triple//3%2 == d%2
        hist[a,d][triple//3] += 1
    return dict(hist)


def queens(args, exe):
    expected = {
        (25,118):{46:50}, (25,114):{42:100,44:150},
        (29,161):{61:29,63:29}, (31,185):{71:62},
    }
    boards = []
    for n,cap in ((25,4),(29,1),(31,1)):
        h = n//2
        layers, steps = read_maps(exe,n,cap)
        assert len(layers[0]) == 2
        if n == 25:
            assert [t for t,_ in steps] == list(NODES25)
            assert set(layers) == {0,4} and len(layers[4]) == 10
            assert sum(sum(v) for _,v in steps) == 4
        else:
            assert set(layers) == {0}
        unique = set()
        for fs in layers.values():
            for f in fs:
                p = reflected(f)
                for t in range(n):
                    # Undo the normalization of the fixed source of the reflected board.
                    unique.add(tuple((p[(i-t)%n]-t)%n for i in range(n)))
        assert len(unique) == n*sum(map(len,layers.values()))
        boards.extend((n,p) for p in sorted(unique))
        largest = h*(h+1)-h-(n*n-1)//24
        budget = (n*n+15)//12
        signed = [0,0]
        for e in range(cap+1,largest+1):
            d = largest-e
            upper = (d+ONE[h]+ZERO[h])//3
            signed[d%2] = max(signed[d%2],upper-(upper-d)%2)
        assert signed == {25:[52,53],29:[70,69],31:[78,79]}[n] and max(signed)<=budget
        print('Queens', n, 'normalized search nodes',sum(t for t,_ in steps),
              'nonexceptional upper bounds even and odd',signed,flush=True)
    prices = measured_bounds(args, boards)
    assert prices == expected
    print('Physical charts on all',len(boards),'exceptional labeled queens boards:',prices,flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild-one-guard',type=Path,metavar='TWELVE_SITE_LINE_TABLE')
    args = parser.parse_args()
    if not __debug__: parser.error('Enable Python assertions.')
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        if args.rebuild_one_guard: rebuild_one_guard(args.rebuild_one_guard,tmp)
        prices = native_args(tmp)
        check_depths(prices)
        cutoff21()
        arcs = build('verify_complete_diagonal_arcs',tmp)
        controls(arcs)
        queens(prices,arcs)


if __name__ == '__main__':
    main()
