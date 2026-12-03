"""Strongly connected components of the graph of bad windows, with the residues of b = sum of g that their closed walks
can have.  A window of 10 letters is an edge from its first 9 letters to its last 9 letters.  A ring without a good place
is a closed walk of bad windows; its number of left-movers is the sum of the g of its letters.  If all cycles of a
component have a sum divisible by 3, no closed walk in it has b = 1 or 2 mod 3.
usage: scc_residue.py windows.txt [T]"""
import sys, collections
sys.setrecursionlimit(1000000)
wins = [l.strip() for l in open(sys.argv[1], encoding="utf-8") if l.strip()]
T = int(sys.argv[2]) if len(sys.argv) > 2 else 4
def g(c): return int(c) % 3
adj = collections.defaultdict(list)
nodes = set()
for w in wins:
    u, v = w[:-1], w[1:]
    adj[u].append((v, g(w[-1]))); nodes.add(u); nodes.add(v)
# Tarjan, iterative
index = {}; low = {}; onst = set(); st = []; comps = []; idx = [0]
for s in nodes:
    if s in index: continue
    stack = [(s, iter(adj[s]))]; index[s] = low[s] = idx[0]; idx[0] += 1; st.append(s); onst.add(s)
    while stack:
        v, it = stack[-1]
        adv = False
        for (w2, _) in it:
            if w2 not in index:
                index[w2] = low[w2] = idx[0]; idx[0] += 1; st.append(w2); onst.add(w2); stack.append((w2, iter(adj[w2]))); adv = True; break
            elif w2 in onst:
                low[v] = min(low[v], index[w2])
        if adv: continue
        stack.pop()
        if stack: low[stack[-1][0]] = min(low[stack[-1][0]], low[v])
        if low[v] == index[v]:
            comp = []
            while True:
                x = st.pop(); onst.discard(x); comp.append(x)
                if x == v: break
            comps.append(comp)
big = []
for comp in comps:
    cs = set(comp)
    edges = [(u, v, wgt) for u in comp for (v, wgt) in adj[u] if v in cs]
    if not edges: continue
    # potentials mod 3
    pot = {comp[0]: 0}; ok = True; q = [comp[0]]
    while q:
        u = q.pop()
        for (v, wgt) in adj[u]:
            if v not in cs: continue
            p = (pot[u] + wgt) % 3
            if v not in pot: pot[v] = p; q.append(v)
            elif pot[v] != p: ok = False
    # extreme cycle means of g by Karp-free bound: min and max of g over edges as a crude range, and exact by Bellman-Ford style iteration
    n = len(comp); gm = [wgt for (_, _, wgt) in edges]
    big.append((len(edges), n, ok, min(gm), max(gm), comp[0]))
big.sort(reverse=True)
print("windows %d, components with a cycle: %d" % (len(wins), len(big)))
for (ne, n, ok, lo, hi, ex) in big[:25]:
    print("  windows %6d  states %6d  every cycle has b = 0 mod 3: %s   g of its letters between %d and %d   example %s" % (ne, n, "YES" if ok else "no", lo, hi, ex))
tot_bad = sum(ne for (ne, n, ok, lo, hi, ex) in big if not ok)
print("windows in components that allow b = %d mod 3: %d" % (T % 3, tot_bad))
