"""Best monotone word of a ring inside its minimal lift (mono_lift.exe).  usage: minlift_flat.py ringspec [maxnodes] [maxW]"""
import sys, subprocess, time
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
spec = sys.argv[1]; maxnodes = sys.argv[2] if len(sys.argv) > 2 else "400000000"; maxW = int(sys.argv[3]) if len(sys.argv) > 3 else 40
body, rep = (spec.split("x") + ["1"])[:2]
w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
a = len(w); b = sum(g for h, g in w); n = a + b; e = sum(h for h, g in w); L = a * b - e
arr = ns["build"](w)
seq = []
for k in range(a - 1, -1, -1):
    seq.append("R"); seq.extend(["L"] * w[k][1])
mask = sum(1 << p for p in range(n) if seq[p] == "L")
delta = {0: 3, 1: 2, 2: 4}[(a * b) % 3]
Wst = (-L) % 3
while Wst % 2:
    Wst += 3
print("ring %s a=%d b=%d e=%d L=%d budget e+delta=%d" % (spec, a, b, e, L, e + delta), flush=True)
while Wst <= maxW:
    T = (L + Wst) // 3; t0 = time.time()
    out = subprocess.run([W + "mono_lift.exe", str(n), str(T), ",".join(map(str, arr)), maxnodes, "%x" % mask], capture_output=True, text=True).stdout
    first = out.splitlines()[0] if out else "no output"
    print("  W=%d T=%d: %s  (%.1fs)" % (Wst, T, first[:70], time.time() - t0), flush=True)
    if "FOUND" in first:
        break
    Wst += 6
