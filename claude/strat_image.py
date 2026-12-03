"""Image automaton of the strategy: sets of (classes of) states that the strategy can be in after a word, whatever
the state before.  usage: strat_image.py file.aut [maxsets=2000000]"""
import sys
from collections import deque
lines = open(sys.argv[1], encoding="utf-8").read().split("\n")
maxsets = int(sys.argv[2]) if len(sys.argv) > 2 else 2000000
NS, nseeds, LS = map(int, lines[0].split())
lasth = []; tr = []
for v in range(NS):
    p = list(map(int, lines[1 + v].split())); lasth.append(p[0]); tr.append(p[1:7])
ends = {}
for l in lines[1 + NS + nseeds:]:
    if l.startswith("E "):
        _, u, bits = l.split(); ends[u] = bits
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
ids = sorted(set(c)); K = len(ids)
ctr = [None] * K; clh = [0] * K
for v in range(NS):
    ctr[c[v]] = tuple(c[t] if t >= 0 else -1 for t in tr[v]); clh[c[v]] = lasth[v]
start = {}
for h in (1, 2):
    start[h] = frozenset(k for k in range(K) if clh[k] == h)
seen = {}; q = deque()
for h in (1, 2):
    seen[start[h]] = 0; q.append(start[h])
sizes = {}
while q:
    S = q.popleft()
    for l in range(6):
        T = frozenset(ctr[k][l] for k in S if ctr[k][l] >= 0)
        if not T or T in seen:
            continue
        seen[T] = seen[S] + 1; q.append(T)
        if len(seen) > maxsets:
            print("more than %d image sets: stopped" % maxsets); q.clear(); break
from collections import Counter
cs = Counter(len(S) for S in seen)
print("classes %d; image sets reached from the full sets: %d; sizes: %s" % (K, len(seen), " ".join("%d:%d" % (k, cs[k]) for k in sorted(cs))))
print("largest depth at which a new set appears: %d" % max(seen.values()))
