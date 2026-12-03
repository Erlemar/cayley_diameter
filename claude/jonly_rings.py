"""Exhaustive right-jumps-only search (jonly.exe, potential rule) on rings given in reading order.
usage: jonly_rings.py ringfile mode [maxrings] [maxnodes]     lines of h;g tokens"""
import subprocess
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapreal as lr
import lapx
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/jonly.exe"
path = sys.argv[1]; mode = sys.argv[2]
maxr = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
maxnodes = sys.argv[4] if len(sys.argv) > 4 else "3000000"
lines = []; meta = []; n0 = None
for line in open(path, encoding="utf-8"):
    hs, gs = lapx.parse(line)
    a = len(hs)
    if a < 3:
        continue
    b = sum(gs)
    if b % 3 or sum(hs) % 2:
        continue
    hh = [hs[a - 1 - r] for r in range(a)]
    gg = [gs[a - 1 - r] for r in range(a)]
    R = lr.Real(hh, gg)
    n = R.n
    if n0 is None:
        n0 = n
    if n != n0:
        continue
    arr = [R.t[p] % n for p in range(n)]
    left = [p for p in range(n) if R.t[p] < p]
    lines.append(",".join(map(str, arr)) + " " + " ".join(map(str, left)))
    meta.append(line.strip())
    if len(lines) >= maxr:
        break
out = subprocess.run([EXE, str(n0), mode, maxnodes], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
stats = {}; shown = 0
for m, ln in zip(meta, out.splitlines()):
    key = "found" if "FOUND" in ln else ("limit" if "LIMIT" in ln else "none")
    stats[key] = stats.get(key, 0) + 1
    if key != "found" and shown < 8:
        shown += 1
        print("   %s: %s   [%s]" % (key, m, ln.strip()[:60]))
print("n=%d mode=%s: %d rings: %s" % (n0, mode, len(meta), stats))
