"""The strategy automaton written by lapstrat2 (file .aut): minimisation and synchronisation.
usage: strat_sync.py file.aut"""
import sys
from collections import deque
lines = open(sys.argv[1], encoding="utf-8").read().split("\n")
NS, nseeds, LS = map(int, lines[0].split())
lasth = []; tr = []
for v in range(NS):
    p = list(map(int, lines[1 + v].split())); lasth.append(p[0]); tr.append(p[1:7])
seeds = [(l.split()[0], int(l.split()[1])) for l in lines[1 + NS:1 + NS + nseeds]]
ends = {}
for l in lines[1 + NS + nseeds:]:
    if l.startswith("E "):
        _, u, bits = l.split(); ends[u] = bits
print("states %d, seeds %d, endings %d" % (NS, len(seeds), len(ends)))
# minimisation: same h_prev and same answer to every ending, then refine by transitions
sig = [(lasth[v],) + tuple(ends[u][v] for u in sorted(ends)) for v in range(NS)]
cls = {}; c = [0] * NS
for v in range(NS):
    c[v] = cls.setdefault(sig[v], len(cls))
while True:
    cls2 = {}; c2 = [0] * NS
    for v in range(NS):
        k = (c[v],) + tuple(c[t] if t >= 0 else -1 for t in tr[v])
        c2[v] = cls2.setdefault(k, len(cls2))
    if len(cls2) == len(set(c)):
        break
    c = c2
ncls = len(set(c))
print("classes of states with the same behaviour (endings and all futures): %d" % ncls)
# pair graph on classes: do two runs reading the same letters merge?
ctr = {}
for v in range(NS):
    ctr[c[v]] = tuple(c[t] if t >= 0 else -1 for t in tr[v])
clh = {c[v]: lasth[v] for v in range(NS)}
ids = sorted(ctr)
pairs = [(p, q) for i, p in enumerate(ids) for q in ids[i + 1:] if clh[p] == clh[q]]
succ = {}
for (p, q) in pairs:
    out = []
    for l in range(6):
        a, b = ctr[p][l], ctr[q][l]
        if a < 0 or b < 0 or a == b:
            continue
        out.append((min(a, b), max(a, b)))
    succ[(p, q)] = out
# longest path / cycles in the pair graph
state = {}; depth = {}
sys.setrecursionlimit(1000000)
cyc = [0]
def dfs(x):
    state[x] = 1; best = 0
    for y in succ.get(x, []):
        if state.get(y, 0) == 1:
            cyc[0] += 1; best = 10 ** 9; continue
        if state.get(y, 0) == 0:
            dfs(y)
        best = max(best, min(10 ** 9, depth[y] + 1))
    depth[x] = best; state[x] = 2
for x in pairs:
    if state.get(x, 0) == 0:
        dfs(x)
inf = sum(1 for x in pairs if depth[x] >= 10 ** 9)
fin = [depth[x] for x in pairs if depth[x] < 10 ** 9]
print("pairs of distinct classes with the same h_prev: %d; pairs that some word keeps apart for ever: %d; longest time to merge among the others: %d" % (len(pairs), inf, max(fin) if fin else 0))
