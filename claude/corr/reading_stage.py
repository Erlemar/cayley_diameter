"""Reading stage of a ring history: moves on the real line from the arrangement after the laps to the arrangement
that the seam tester starts from (its 13-token line at the left end, everything else at its final place).
A move rotates four neighbouring places: "p>" takes the token at place p to p + 3, "p<" takes the token at p + 3
to p.  Iterative deepening over all such moves; lower bound from the inversions relative to the goal.
usage: reading_stage.py real_ranks tester_ranks maxmoves"""
import sys
real = [int(x) for x in sys.argv[1].split(",")]; tester = [int(x) for x in sys.argv[2].split(",")]; MAXM = int(sys.argv[3])
n = len(real); m = len(tester)
goal = tester + list(range(m, n))
assert sorted(goal) == list(range(n)) and sorted(real) == list(range(n))
pos = {r: i for i, r in enumerate(goal)}
a0 = [pos[r] for r in real]      # sort a0 to the identity
def inv(a): return sum(1 for i in range(len(a)) for j in range(i + 1, len(a)) if a[i] > a[j])
def need(v):
    t = (v + 2) // 3
    if (t ^ v) & 1: t += 1
    return t
print("goal arrangement (ranks by place): " + ",".join(map(str, goal)))
print("inversions relative to the goal: %d, so at least %d moves" % (inv(a0), need(inv(a0))))
sys.setrecursionlimit(10000)
failed = {}
path = []
def dfs(a, v, rem):
    if v == 0: return True
    if need(v) > rem: return False
    key = tuple(a)
    if failed.get(key, -1) >= rem: return False
    cands = []
    for p in range(n - 3):
        x = a[p]; dl = sum(-1 if a[p + i] < x else 1 for i in (1, 2, 3)); cands.append((dl, p, 0))
        x = a[p + 3]; dl = sum(-1 if a[p + i] > x else 1 for i in (0, 1, 2)); cands.append((dl, p, 1))
    cands.sort()
    for dl, p, d in cands:
        if need(v + dl) > rem - 1: continue
        if d == 0: a[p:p + 4] = a[p + 1:p + 4] + [a[p]]
        else: a[p:p + 4] = [a[p + 3]] + a[p:p + 3]
        ok = dfs(a, v + dl, rem - 1)
        if d == 0: a[p:p + 4] = [a[p + 3]] + a[p:p + 3]
        else: a[p:p + 4] = a[p + 1:p + 4] + [a[p]]
        if ok:
            path.append("%d%s" % (p, ">" if d == 0 else "<")); return True
    failed[key] = rem
    return False
v0 = inv(a0); found = None
for M in range(need(v0), MAXM + 1, 2):
    failed.clear(); del path[:]
    if dfs(list(a0), v0, M): found = M; break
if found is None:
    print("NO sequence of at most %d moves reaches the tester's arrangement" % MAXM)
else:
    mv = path[::-1]
    print("reading stage: %d moves: %s" % (found, " ".join(mv)))
    a = list(real)
    for s in mv:
        p = int(s[:-1])
        if s[-1] == ">": a[p:p + 4] = a[p + 1:p + 4] + [a[p]]
        else: a[p:p + 4] = [a[p + 3]] + a[p:p + 3]
    print("arrangement after the reading stage equals the goal: %s" % (a == goal))
