"""As flat_retyped.py, but only the number of laps p = (a - 5) / 3 (a = 2 mod 3) and a list of offsets.
usage: flat_retyped2.py a off1,off2,... [nodes]"""
import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.path.insert(0, W)
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}
exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
import exact3
a = int(sys.argv[1]); offs = [int(t) for t in sys.argv[2].split(",")]
NODES = int(sys.argv[3]) if len(sys.argv) > 3 else 2000000000
b = a; n = 2 * a
w = [(1, 1)] * a
seq, disp = nsd["ring_disp"](w)
arr = [(x + disp[x]) % n for x in range(n)]
Rpos = [x for x in range(n) if seq[x] == "R"]; Lpos = [x for x in range(n) if seq[x] == "L"]
budget = (a * b + 4) // 3
p = (a - 5) // 3
print("flat ring a = %d, n = %d, budget %d, laps %d, budget of the remainder %d" % (a, n, budget, p, budget - p * a), flush=True)
q = 0
first = min(range(b), key=lambda m: (Lpos[m] - Rpos[q]) % n)
for off in offs:
    pr = Rpos[q]; pl = Lpos[(first + off) % b]
    typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
    lefts = [x for x in range(n) if typ[x] == "L"]
    y = g["remainder"](n, arr, lefts, p)
    if y is None:
        print("  offset %d: no remainder" % off); continue
    print("  offset %d: remainder %s" % (off, ",".join(map(str, y))), flush=True)
    L, d, word = exact3.exact3(y, maxnodes=NODES)
    print("  offset %d: remainder L %d, d %s, total %s" % (off, L, d, None if d is None else p * a + d), flush=True)
