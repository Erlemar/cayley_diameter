"""Flat ring (1;1)^a, a = 2 mod 3: the wide line (retyped pair with lambda* at the given offset, (a-5)/3 laps, one more
jump of the right-mover before the block), solved exactly by monotone moves within the budget.
usage: flat_wide_line.py a [offset=4] [seconds=600]"""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
a = int(sys.argv[1]); off = int(sys.argv[2]) if len(sys.argv) > 2 else 4; TL = int(sys.argv[3]) if len(sys.argv) > 3 else 600
assert a % 3 == 2
n = 2 * a; p = (a - 5) // 3; budget = (a * a + 4) // 3 - p * a
w = [(1, 1)] * a
seq, disp = nsd["ring_disp"](w)
arr = [(x + disp[x]) % n for x in range(n)]
Rpos = [x for x in range(n) if seq[x] == "R"]; Lpos = [x for x in range(n) if seq[x] == "L"]
q = 3
first = min(range(a), key=lambda m: (Lpos[m] - Rpos[q]) % n)
pr = Rpos[q]; pl = Lpos[(first + off) % a]
typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
lefts = [x for x in range(n) if typ[x] == "L"]
y = g["remainder"](n, arr, lefts, p)
s = Rpos[(q - 1) % a]
assert typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L"
y = list(y)
t0, t1, t2, t3 = y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n]
y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n] = t1, t2, t3, t0
base = (s + 3) % n
rk = [(y[(base + i) % n] - base) % n for i in range(n)]
far = max(abs(rk[i] - i) for i in range(n))
print("a = %d, n = %d, laps %d, budget of the remainder %d, one move for the extra jump; largest displacement in the line %d" % (a, n, p, budget, far), flush=True)
out = subprocess.run([W + "segcost2.exe", "line", ",".join(map(str, rk)), str(budget - 1)], capture_output=True, text=True, timeout=TL).stdout
print("line solver:", out.split("\n")[0][:200])
