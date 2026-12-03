"""The balanced part of the avoiding graph (file written by avoid.exe): strongly connected components and the
periodic words on its cycles.   usage: balanced_part.py [file]"""
import sys
from collections import defaultdict
path = sys.argv[1] if len(sys.argv) > 1 else "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/avoid_balanced.txt"
succ = defaultdict(list)
for line in open(path, encoding="utf-8"):
    p = line.split()
    if len(p) == 2:
        w, c = p
        succ[w].append((w[1:] + c, c))
nodes = sorted(set(succ) | set(v for l in succ.values() for v, _ in l))
def show(w):
    return " ".join("%d;%d" % (int(c) // 3 + 1, int(c) % 3) for c in w)
# Tarjan
index = {}; low = {}; onst = set(); st = []; comps = []; cnt = [0]
sys.setrecursionlimit(100000)
def dfs(v):
    index[v] = low[v] = cnt[0]; cnt[0] += 1; st.append(v); onst.add(v)
    for u, _ in succ.get(v, []):
        if u not in index:
            dfs(u); low[v] = min(low[v], low[u])
        elif u in onst:
            low[v] = min(low[v], index[u])
    if low[v] == index[v]:
        comp = []
        while True:
            u = st.pop(); onst.discard(u); comp.append(u)
            if u == v:
                break
        comps.append(comp)
for v in nodes:
    if v not in index:
        dfs(v)
print("nodes %d, edges %d" % (len(nodes), sum(len(l) for l in succ.values())))
k = 0
for comp in comps:
    cs = set(comp)
    edges = [(v, u, c) for v in comp for u, c in succ.get(v, []) if u in cs]
    if not edges:
        continue
    k += 1
    if len(edges) == len(comp):
        v = min(comp); word = ""; u = v
        while True:
            nxt = [(x, c) for x, c in succ[u] if x in cs][0]
            word += nxt[1]; u = nxt[0]
            if u == v:
                break
        # primitive root, least rotation
        n = len(word)
        for d in range(1, n + 1):
            if n % d == 0 and word[:d] * (n // d) == word:
                root = word[:d]; break
        root = min(root[i:] + root[:i] for i in range(len(root)))
        gsum = sum(int(c) % 3 - 1 for c in root)
        print("  cycle %d: period %d: ( %s )   sum of (gap - 1) over a period: %d, sum of h: %d" % (k, len(root), show(root), gsum, sum(int(c) // 3 + 1 for c in root)))
    else:
        print("  component %d: %d nodes, %d edges (not a simple cycle)" % (k, len(comp), len(edges)))
        for v in sorted(comp)[:6]:
            print("       ", show(v), "->", ", ".join(show(c) for u, c in succ[v] if u in cs))
print("transient connections between cycles:", sum(1 for v in nodes for u, _ in succ.get(v, []) if True) - sum(len([1 for v in comp for u, c in succ.get(v, []) if u in set(comp)]) for comp in comps))
