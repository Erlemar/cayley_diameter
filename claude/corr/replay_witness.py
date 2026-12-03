"""Independent replay of the line witnesses written by seamtest8w (SEAM_WITNESS).
For every witness: the ranks are a permutation; every move rotates four neighbouring places (p> : the token at p
goes to p + 3; p< : the token at p + 3 goes to p); the number of inversions falls with every move; the line ends
sorted; the number of moves equals the stated one; 3 * moves <= budget and rest = budget - 3 * moves.
usage: python replay_witness.py witness.txt"""
import sys
def inv(a): return sum(1 for i in range(len(a)) for j in range(i + 1, len(a)) if a[i] > a[j])
blocks = open(sys.argv[1], encoding="utf-8").read().strip().split("\n\n")
ok = 0; bad = 0
for b in blocks:
    d = {}
    for line in b.splitlines():
        key, _, rest = line.partition(" ")
        d[key] = rest
    rank = [int(x) for x in d["LINE"].split("rank=")[1].split()[0].split(",")]
    n = int(d["LINE"].split("tokens=")[1].split()[0])
    acc = d["ACCOUNT"].split()
    moves = int(acc[0].split("=")[1]); cost = int([x for x in acc if x.startswith("cost=")][0].split("=")[1])
    budget = int([x for x in acc if x.startswith("budget=")][0].split("=")[1]); rest = int([x for x in acc if x.startswith("rest=")][0].split("=")[1])
    good = len(rank) == n and sorted(rank) == list(range(n))
    a = rank[:]; mv = d["MOVES"].split(); cur = inv(a)
    for m in mv:
        p = int(m[:-1])
        if m[-1] == ">": a[p:p + 4] = a[p + 1:p + 4] + [a[p]]
        else: a[p:p + 4] = [a[p + 3]] + a[p:p + 3]
        nxt = inv(a)
        if nxt >= cur: good = False
        cur = nxt
    good = good and a == sorted(a) and len(mv) == moves and cost == 3 * moves and cost <= budget and rest == budget - cost
    if good: ok += 1
    else: bad += 1; print("FAILS:", d["SEAM"], "|", d["FUNC"])
print("witnesses %d, replayed and accounted correctly %d, failing %d" % (len(blocks), ok, bad))
