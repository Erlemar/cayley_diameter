"""Right-jumps-only words on tight rings (h_i in {1,2}, every left-mover skipped).  Reads rings "h0 g0 h1 g1 ..."
from a file made by tight_gen.py, builds the permutation, and runs jonly.exe.
usage: jonly_tight.py a ringfile mode [maxrings] [maxnodes]"""
import subprocess
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/jonly.exe"
a = int(sys.argv[1]); path = sys.argv[2]; mode = sys.argv[3]
maxr = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 9
maxnodes = sys.argv[5] if len(sys.argv) > 5 else "3000000"
rings = []
for line in open(path, encoding="utf-8"):
    v = [int(x) for x in line.split()]
    if len(v) != 2 * a:
        continue
    rings.append((v[0::2], v[1::2]))
rings = rings[:maxr]
lines = []; meta = []
for h, g in rings:
    b = sum(g); n = a + b
    if b % 3:
        continue
    gg.N, gg.A, gg.B = n, a, b
    # word: gap g[a-1] first, then R_0, gap g[0], R_1, ...
    word = "L" * g[a - 1]
    for i in range(a):
        word += "R"
        if i < a - 1:
            word += "L" * g[i]
    res = gg.build(word, h)
    if res is None:
        continue
    arr, pi = res
    if gg.lmin(arr) != a * b - sum(h):
        continue
    if sum(x % 3 for x in h) % 2:
        continue
    left = [p for p in range(n) if word[p] == "L"]
    lines.append(",".join(map(str, arr)) + " " + " ".join(map(str, left)))
    meta.append((h, g, n))
if not lines:
    print("no instance"); sys.exit()
n = meta[0][2]
out = subprocess.run([EXE, str(n), mode, maxnodes], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
stats = {}; shown = 0
for (h, g, _n), ln in zip(meta, out.splitlines()):
    key = "found" if "FOUND" in ln else ("limit" if "LIMIT" in ln else "none")
    stats[key] = stats.get(key, 0) + 1
    if key != "found" and shown < 6:
        shown += 1
        print("   %s: h=%s g=%s" % (key, h, g))
print("a=%d n=%d mode=%s: %d rings with even psi: %s" % (a, n, mode, len(meta), stats))
