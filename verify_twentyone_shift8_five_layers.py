"""Check the top odd adjacent-distance layers at a fixed 21-site five-run of shift eight."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations
from math import comb
from pathlib import Path

from verify_partial_adjacent_maxima import complete_defect, defect
from verify_twentyone_rotation_support import defect_counts
from verify_twentyone_shift9_layers import physical_methods, reduced_orders
from wrapped4_general import minimum_lift, outgoing_counts


def insert_strip(k, s, reduced):
    """Insert the k arrows s+j -> j in the ordinary permutation diagram."""
    return (*[k+x for x in reduced[:s]], *range(k), *[k+x for x in reduced[s:]])


def strip_controls():
    for size in range(2, 9):
        distribution = Counter(defect(p) for p in permutations(range(size)))
        smaller = Counter(defect(p) for p in permutations(range(size-1)))
        for k in range(1, min(size, 5)+1):
            for s in range(min(k, size)+1):
                counts = Counter()
                for p in permutations(range(size)):
                    correction = sum(max(0,i-p[i]) for i in range(s))
                    q = defect(insert_strip(k,s,p))
                    assert q == k*s + defect(p) - 2*correction
                    counts[q] += 1
                least = k*s-comb(s,2)
                assert min(counts) == least and counts[least] == 1
                if s == 2:
                    expected = Counter({2*k+q:a for q,a in distribution.items()})
                    for q,a in smaller.items():
                        expected[2*k-1+q] += a
                        expected[2*k+1+q] -= a
                    assert all(v >= 0 for v in expected.values()) and counts == +expected


def board(reduced, s):
    relative = insert_strip(5,s,reduced)
    return tuple((relative[(i+s)%21]+8)%21 for i in range(21))


def census():
    maxima = {}
    for b in range(21):
        fixed = [(i,(8+i-b)%21) for i in range(5)]
        maxima[b] = b*(21-b)-complete_defect(21,fixed)[0]
    assert {b:t for b,t in maxima.items() if t >= 101} == {8:104,9:103,10:101}
    moved3 = [defect_counts(m)[3] for m in range(2,7)]
    assert moved3 == [0,0,6,10,5]
    count3 = sum(x*comb(16,m) for m,x in enumerate(moved3,2))
    assert count3 == 94_640
    identity = list(range(16))
    for i,j in combinations(range(16),2):
        p = identity.copy()
        p[i],p[j] = p[j],p[i]
        assert defect(p) == 1
    # The width-eight orders move at most six sites and satisfy the six-site
    # sorting theorem at widths 8,13. Only the other two widths need a chart.
    labeled = [(103,board(identity,1))]
    for changes in reduced_orders(16):
        p = [changes.get(i,i) for i in range(16)]
        assert defect(p) == 2
        labeled.append((101,board(p,1)))
    p = identity.copy()
    p[0],p[1] = p[1],p[0]
    labeled.append((101,board(p,2)))
    assert len(labeled) == len({p for _,p in labeled}) == 4_762
    for radius,p in labeled:
        assert p[:5] == tuple(range(8,13)) and sum(outgoing_counts(minimum_lift(p))) == radius
    counts = Counter(r for r,_ in labeled)
    counts.update({103:comb(16,2),101:count3})
    assert counts == {101:99_401,103:121}
    print('Odd layers at a fixed five-run of shift eight', sorted(counts.items()), flush=True)
    return labeled


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--strip-controls',action='store_true',help='Exhaustively check the general strip identity through eight free sites')
    args = parser.parse_args()
    if args.strip_controls:
        strip_controls()
    labeled = census()
    if args.tables:
        methods = physical_methods(labeled,args.tables,35)
        assert methods == {101:[0,4729,30,2,0,0],103:[0,1,0,0,0,0]}
        print('Physical budgets at 35', methods, flush=True)
