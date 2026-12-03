"""Rotate selected triples by two positions with at least two ordinary bins in every gap."""
from collections import Counter
from random import Random

from verify_four_twisted_bin_patch import order
from verify_nonlocal_twisted_bins import interval_word
from verify_overlapping_bin_presort import preparations, prepare_word, transition_tables
from verify_scattered_bin_rotations import gap_tile, relative_order
from wrapped4_general import minimum_lift, shifted
from wrapped4_growth import all_cut_bounds, envelope
from wrapped4_intervals import insert_physical_many
from wrapped4_triple_tiles import MIRRORS
from wrapped4_twisted_triples import replay, separate_word


def guarded_preparation(shape, words, initial, fees):
    k = len(shape)
    # The reflected nine-site windows move from right to left on each part.
    path = []
    for start, part in ((0, shape[:2]), (2, shape[2:])):
        size = len(part)
        reflected = tuple(MIRRORS[x] for x in reversed(part))
        w = prepare_word(reflected, words, initial, fees)
        mirror = [-(1 if z > 0 else -1)*(3*size-abs(z)-2) for z in w]
        path.extend(shifted(mirror, 3*start, 3*k))
    assert len(path) <= 2*k+5
    for cut, (low, high) in enumerate(all_cut_bounds(envelope(3*k, path))):
        if cut % 3 == 0:
            assert cut-3*(k-2) <= low <= high <= cut+6
    return path


def gap_imbalances(gaps, net):
    k, target = len(gaps), abs(net)
    base = min(target, k-((k-target) % 2))
    js = [v % 2 for v in gaps]
    odd = sum(js)
    if base < odd:
        needed = (odd-base)//2
        for i, v in enumerate(js):
            if v and needed:
                js[i] = -1
                needed -= 1
    else:
        needed = (base-odd)//2
        # Each even gap can take two. A length of at least four saves two turns.
        for i in sorted(range(k), key=lambda i: gaps[i] == 2):
            if not js[i] and needed:
                js[i] = 2
                needed -= 1
    assert needed == 0
    before = list(js)
    leftover = target-base
    if leftover:
        # If base < odd here, necessarily odd == k and base == k-1, which
        # is impossible because base and odd have the same parity.
        assert min(js) >= 0
        for i, size in enumerate(gaps):
            step = min(leftover, size-js[i])
            js[i] += step
            leftover -= step
        assert not leftover
    assert sum(js) == target
    if net < 0:
        js = [-x for x in js]
    return before, js


def base_price(size, j):
    return (6 if size == 2 else 4) if abs(j) == 2 else 2


def check_bound(gaps, h):
    k = len(gaps)
    net = h-(k-4)
    base, js = gap_imbalances(gaps, net)
    bill = sum(base_price(size, a) if abs(a) == abs(b) else 3*abs(b)+2
               for size, a, b in zip(gaps, base, js))
    charge = 2*k+5 + bill-6*(k-2)
    assert charge <= 3*(h*h//4)+1+(h % 2)
    return base, js


def physical(gaps, t, shape, tables):
    k, m = len(gaps), len(shape)
    sites = [gaps[-1]]
    for v in gaps[:-1]:
        sites.append(sites[-1]+v+1)
    sigma = relative_order(m, sites, 2)
    y = [(value+t) % m for value in sigma]
    if t < 2 or t > m-k+2:
        assert 2*(k-2)*(m-k)**2 >= k*k*(m-1)
        w = separate_word(minimum_lift(y), shape)
    else:
        base, js = check_bound(gaps, m-2*t)
        active = tuple(shape[i] for i in sites)
        host = guarded_preparation(active, *tables)
        gaps_to_insert = []
        for i, (site, size, start, j) in enumerate(zip(sites, gaps, base, js)):
            part = tuple(shape[(site+1+v) % m] for v in range(size))
            q = (size-j)//2
            if abs(start) == abs(j):
                tile, maximum = interval_word(part,j), base_price(size,j)
            else:
                tile, maximum = gap_tile(part,j), 3*abs(j)+2
            cost = len(tile[2])+len(tile[3])-3*q*(size-q)
            assert tile[1] == 3*q and cost <= maximum, (part,start,j,tile[1],q,cost,maximum)
            gaps_to_insert.append((3*((i+1) % k), tile))
        core = order(tuple((i-2) % k for i in range(k)), active)
        board, w = insert_physical_many(core,6,host,gaps_to_insert)
        assert board == list(order(y,shape))
    assert len(w) <= ((3*m)**2//4+4)//3
    replay(y,shape,w)
    return len(w)


def verify():
    rng = Random(774)
    words = preparations()
    tables = words, *transition_tables(words)
    counts = Counter()
    for k in range(14,45):
        for case in range(38):
            gaps = [rng.choice((2,2,2,2,3,4,5,6,8,12)) for _ in range(k)]
            for i in rng.sample(range(k),5):
                gaps[i] = max(3,gaps[i])
            if case == 0:
                gaps = [3]*5+[2]*(k-5)
            for t in range(2,sum(gaps)+3):
                check_bound(gaps, k+sum(gaps)-2*t)
                counts['quota choices'] += 1
            if k in (14,16,20) and case < 8:
                m = k+sum(gaps)
                t = (m//2, m//2-1, m//2+1, 2, m-k+2, 0, 1, m-1)[case]
                s = tuple(rng.randrange(6) for _ in range(m))
                counts['physical turns'] += physical(gaps,t,s,tables)
                counts['boards'] += 1
    print('Two-position shifts with separated marks',dict(counts),flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
