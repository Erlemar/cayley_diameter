"""Closed walks of bad words (see cover_check.py): strongly connected parts, and short closed walks with as many
left-movers as rows.  usage: cover_cycles.py tablefile alphabetmask [maxK=6]"""
import sys, collections
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.argv = [sys.argv[0]] + sys.argv[1:]
src = open(W + "cover_check.py", encoding="utf-8").read().split("# largest and smallest mean number")[0]
import io, contextlib
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    exec(compile(src, "cover_check", "exec"))
verts = sorted(alive)
adj = {w: [s for s in succ.get(w, []) if s in alive] for w in verts}
# strongly connected parts (Tarjan, iterative)
index = {}; low = {}; onst = set(); st = []; comps = []; counter = [0]
for root in verts:
    if root in index:
        continue
    work = [(root, 0)]
    while work:
        v, i = work[-1]
        if i == 0:
            index[v] = low[v] = counter[0]; counter[0] += 1; st.append(v); onst.add(v)
        if i < len(adj[v]):
            work[-1] = (v, i + 1)
            w2 = adj[v][i]
            if w2 not in index:
                work.append((w2, 0))
            elif w2 in onst:
                low[v] = min(low[v], index[w2])
        else:
            work.pop()
            if work:
                u = work[-1][0]; low[u] = min(low[u], low[v])
            if low[v] == index[v]:
                comp = []
                while True:
                    x = st.pop(); onst.discard(x); comp.append(x)
                    if x == v:
                        break
                comps.append(comp)
comps = [c for c in comps if len(c) > 1 or c[0] in adj[c[0]]]
print("bad words on closed walks: %d, strongly connected parts: %d (sizes %s)" % (len(verts), len(comps), sorted(len(c) for c in comps)))
fmt = lambda w: " ".join("%d;%d" % (l // 3 + 1, l % 3) for l in w)
for comp in comps:
    cs = set(comp)
    gs = [w[1] % 3 for w in comp]
    letters = sorted({w[1] for w in comp})
    print("part of %d words: letters at the place of the seam %s" % (len(comp), " ".join("%d;%d" % (l // 3 + 1, l % 3) for l in letters)))
    # shortest closed walk with total (g - 1) = 0, by search over (vertex, balance), from each start (limited)
    best = None
    for start in comp[:60]:
        q = collections.deque([(start, 0, (start,))]); seen = {(start, 0)}
        while q:
            v, bal, path = q.popleft()
            if len(path) > 14:
                continue
            for s in adj[v]:
                if s not in cs:
                    continue
                nb = bal + (v[1] % 3) - 1
                if s == start and nb == 0:
                    if best is None or len(path) < len(best):
                        best = path
                    q.clear(); break
                if abs(nb) <= 6 and (s, nb) not in seen:
                    seen.add((s, nb)); q.append((s, nb, path + (s,)))
    if best:
        print("   a closed walk with as many left-movers as rows, period %d: %s" % (len(best), " ".join("%d;%d" % (w[1] // 3 + 1, w[1] % 3) for w in best)))
    else:
        print("   no closed walk with as many left-movers as rows of period at most 14 found")
