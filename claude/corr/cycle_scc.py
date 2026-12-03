# Is the cycle of the periodic word isolated in the window graph?  Computes the strongly connected component of its
# vertices (forward reach intersected with backward reach).  If the component is the cycle itself, writes the windows
# without the cycle's vertices to OUT (every closed walk that is not a power of the word lies in OUT).
# usage: python3 cycle_scc.py windows N word OUT
import sys, collections
W, N, word, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
p = len(word); inf = word * (N // p + 3)
cyc = set(inf[i:i + N - 1] for i in range(p))
out = collections.defaultdict(list); inn = collections.defaultdict(list); ne = 0
with open(W, encoding="utf-8") as f:
    for line in f:
        w = line.strip()
        if len(w) != N: continue
        ne += 1; out[w[:-1]].append(w[1:]); inn[w[1:]].append(w[:-1])
present = [v for v in cyc if v in out or v in inn]
print("windows %d; cycle vertices %d, present in the graph %d" % (ne, len(cyc), len(present)))
def reach(adj):
    seen = set(present); st = list(present)
    while st:
        v = st.pop()
        for u in adj.get(v, ()):
            if u not in seen: seen.add(u); st.append(u)
    return seen
F = reach(out); B = reach(inn); S = F & B
print("forward reach %d, backward reach %d, strongly connected component of the cycle %d" % (len(F), len(B), len(S)))
if S == cyc:
    kept = 0
    with open(W, encoding="utf-8") as f, open(OUT, "w", encoding="utf-8", newline="\n") as g:
        for line in f:
            w = line.strip()
            if len(w) != N or w[:-1] in cyc or w[1:] in cyc: continue
            g.write(w + "\n"); kept += 1
    print("the cycle is isolated; windows without its vertices: %d written" % kept)
else:
    print("the cycle is NOT isolated: closed walks can leave it and return")
