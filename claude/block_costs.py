"""Costs of 3x3 'block encounters': every pi in S_6 below the block exchange 3|3 (displacements in [-3,3]),
embedded on 6 consecutive positions of Z_12 (other 6 tokens fixed).  Exact distances from the n=12 BFS table.
Also the same for S_6 embedded in Z_11 / Z_10 to check stability in n.
"""
import itertools
import sys
from collections import defaultdict

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
from dist_lookup import dist


def inv(p):
    return sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])


def is_merge(p):
    """arr[pos] = token; tokens 0..2 = 'L triple' targets (smallest), 3..5 = R triple.  Merge: the tokens that
    start in positions 0..2 keep relative order and those in 3..5 keep relative order."""
    return p[0] < p[1] < p[2] and p[3] < p[4] < p[5]


rows = defaultdict(list)
for p in itertools.permutations(range(6)):
    if any(abs(p[i] - i) > 3 for i in range(6)):
        continue
    ds = []
    for n in (10, 11, 12):
        arr = list(p) + list(range(6, n))
        ds.append(dist(arr))
    rows[(inv(p), ds[2])].append((p, tuple(ds)))

print("band permutations of S_6 (|disp|<=3): count by (inversions, d embedded in n=12)")
tot = 0
for (iv, d), lst in sorted(rows.items()):
    tot += len(lst)
    unstable = sum(1 for (_, ds) in lst if len(set(ds)) > 1)
    merges = sum(1 for (p, _) in lst if is_merge(p))
    print(f"  inv={iv} d={d} excess_over_3={d-3:+d} count={len(lst)} (n-unstable {unstable}; sorted-triple merges {merges})")
print("total", tot)
print("merges of two sorted triples (arr[pos]=token):")
for (iv, d), lst in sorted(rows.items()):
    for p, ds in lst:
        if is_merge(p):
            print(f"   {p} inv={iv} d(n=10,11,12)={ds}")
