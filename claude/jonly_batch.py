"""Right-jump-only search (jonly.exe, potential rule) on a file of rings (h;g tokens), in one batch per size.
Reports how many rings have a word of exactly ab/3 right jumps.  usage: jonly_batch.py ringfile [maxnodes] [mode]"""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
maxnodes = sys.argv[2] if len(sys.argv) > 2 else "20000000"; mode = sys.argv[3] if len(sys.argv) > 3 else "0"
rings = []; lines = []; n = None
for line in open(sys.argv[1], encoding="utf-8"):
    toks = line.split()
    if not toks:
        continue
    w = [(int(t[0]), int(t[2])) for t in toks]
    a = len(w); b = sum(g for h, g in w); n = a + b
    arr = ns["build"](w)
    seq = []
    for k in range(a - 1, -1, -1):
        seq.append("R"); seq.extend(["L"] * w[k][1])
    left = [p for p in range(n) if seq[p] == "L"]
    lines.append(",".join(map(str, arr)) + " " + " ".join(map(str, left))); rings.append((line.strip(), a, b))
out = subprocess.run([W + "jonly.exe", str(n), mode, maxnodes], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout.splitlines()
ok = 0; bad = []
for (ring, a, b), o in zip(rings, out):
    mv = None
    for tok in o.split():
        if tok.startswith("moves="):
            mv = int(tok.split("=")[1])
    if "FOUND" in o and mv == a * b // 3:
        ok += 1
    else:
        bad.append((ring, o[:60]))
print("rings %d, output lines %d, with a word of ab/3 right jumps: %d, others: %d" % (len(rings), len(out), ok, len(bad)))
for x in bad[:10]:
    print("   ", x)
