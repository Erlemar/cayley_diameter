"""Right-jump-only search (jonly.exe, potential rule) and exact distance (tight2.exe) for rings given as h;g tokens.
usage: jonly_rings2.py ringfile [maxnodes]"""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
maxnodes = sys.argv[2] if len(sys.argv) > 2 else "50000000"
for line in open(sys.argv[1], encoding="utf-8"):
    toks = line.split()
    if not toks:
        continue
    w = [(int(t[0]), int(t[2])) for t in toks]
    a = len(w); b = sum(g for h, g in w); n = a + b; e = sum(h for h, g in w)
    arr = ns["build"](w)
    seq = []
    for k in range(a - 1, -1, -1):
        seq.append("R"); seq.extend(["L"] * w[k][1])
    left = [p for p in range(n) if seq[p] == "L"]
    out = subprocess.run([W + "jonly.exe", str(n), "0", maxnodes], input=",".join(map(str, arr)) + " " + " ".join(map(str, left)) + "\n", capture_output=True, text=True).stdout.strip()
    print("a=%d b=%d e=%d  bound ab/3 = %d   %s" % (a, b, e, a * b // 3, out[:150]))
