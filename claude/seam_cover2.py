"""Cyclic words of a two-letter family that contain no universal seam.

Input: the seam file written by lapfam.exe (lines "<digits> <LS>": the factor sigma u as letter indices).
The two letters of the family are mapped to '1' and '2' in increasing order of the index.
The script builds the graph of all words that avoid every seam factor, reduces it to the part that lies on
bi-infinite paths, computes the strongly connected components and reports every component.  If every component
is a simple cycle, the cyclic words without a seam are exactly the powers of these cycles.
usage: seam_cover2.py seamfile"""
import sys
from collections import defaultdict

facts = set()
letters = set()
for line in open(sys.argv[1], encoding="utf-8"):
    p = line.split()
    if not p:
        continue
    facts.add(p[0]); letters.update(p[0])
letters = sorted(letters)
assert len(letters) == 2, letters
mp = {letters[0]: "1", letters[1]: "2"}
facts = sorted(("".join(mp[c] for c in f) for f in facts), key=len)
minimal = []
for f in facts:
    if not any(m in f for m in minimal):
        minimal.append(f)
L = max(len(f) for f in minimal)
print("seam factors %d, minimal %d, longest %d" % (len(facts), len(minimal), L))
print("minimal:", " ".join(minimal))

def ok(w):
    return not any(m in w for m in minimal)

import itertools
nodes = ["".join(t) for t in itertools.product("12", repeat=L - 1) if ok("".join(t))]
ns = set(nodes)
succ = {v: [v[1:] + c for c in "12" if ok(v + c) and (v[1:] + c) in ns] for v in nodes}
alive = set(nodes)
changed = True
while changed:
    changed = False
    indeg = defaultdict(int)
    for v in alive:
        for u in succ[v]:
            if u in alive:
                indeg[u] += 1
    for v in list(alive):
        if indeg[v] == 0 or not any(u in alive for u in succ[v]):
            alive.discard(v); changed = True
print("words of length %d without a seam: %d; on bi-infinite paths: %d" % (L - 1, len(nodes), len(alive)))
# strongly connected components (Tarjan, iterative)
index = {}; low = {}; onst = set(); stack = []; comps = []; counter = [0]
def strong(v0):
    work = [(v0, iter([u for u in succ[v0] if u in alive]))]
    index[v0] = low[v0] = counter[0]; counter[0] += 1; stack.append(v0); onst.add(v0)
    while work:
        v, it = work[-1]
        adv = False
        for u in it:
            if u not in index:
                index[u] = low[u] = counter[0]; counter[0] += 1; stack.append(u); onst.add(u)
                work.append((u, iter([x for x in succ[u] if x in alive])))
                adv = True
                break
            elif u in onst:
                low[v] = min(low[v], index[u])
        if adv:
            continue
        work.pop()
        if work:
            pv = work[-1][0]
            low[pv] = min(low[pv], low[v])
        if low[v] == index[v]:
            comp = []
            while True:
                u = stack.pop(); onst.discard(u); comp.append(u)
                if u == v:
                    break
            comps.append(comp)
for v in sorted(alive):
    if v not in index:
        strong(v)
cyc = []
for comp in comps:
    cs = set(comp)
    edges = sum(1 for v in comp for u in succ[v] if u in cs)
    if edges == 0:
        continue
    simple = all(sum(1 for u in succ[v] if u in cs) == 1 for v in comp)
    # the periodic word of a simple cycle
    word = None
    if simple:
        v = min(comp); w = ""; x = v
        while True:
            y = [u for u in succ[x] if u in cs][0]
            w += y[-1]; x = y
            if x == v:
                break
        # primitive root
        n = len(w)
        for d in range(1, n + 1):
            if n % d == 0 and w == w[:d] * (n // d):
                word = min(w[i:d] + w[:i] for i in range(d)) if d == n else min((w[:d])[i:] + (w[:d])[:i] for i in range(d))
                break
    cyc.append((len(comp), edges, simple, word))
print("components with a cycle: %d" % len(cyc))
for c in sorted(cyc, key=lambda t: (t[3] is None, t[3] or "")):
    print("   nodes %d, edges %d, simple cycle: %s, periodic word: %s" % c)
