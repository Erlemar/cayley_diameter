"""Deterministic pairing-first runs on tight rings.  usage: jgreedy_tight.py a ringfile rule [maxrings]"""
import subprocess, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/jgreedy.exe"
a = int(sys.argv[1]); path = sys.argv[2]; rule = sys.argv[3]
maxr = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 9
lines = []; meta = []
for line in open(path, encoding="utf-8"):
    v = [int(x) for x in line.split()]
    if len(v) != 2 * a:
        continue
    h, g = v[0::2], v[1::2]
    b = sum(g); n = a + b
    if b % 3 or sum(x % 3 for x in h) % 2:
        continue
    gg.N, gg.A, gg.B = n, a, b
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
    left = [p for p in range(n) if word[p] == "L"]
    lines.append(",".join(map(str, arr)) + " " + " ".join(map(str, left)))
    meta.append((h, g, n))
    if len(lines) >= maxr:
        break
n = meta[0][2]
out = subprocess.run([EXE, str(n), rule], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
hist = {}; shown = 0
for (h, g, _n), ln in zip(meta, out.splitlines()):
    k = int(ln.split()[2])
    key = "all origins" if k == n else ("no origin" if k == 0 else "some origins")
    hist[key] = hist.get(key, 0) + 1
    if key != "all origins" and shown < 8:
        shown += 1
        print("   %s (%d of %d): h=%s g=%s" % (key, k, n, h, g))
print("a=%d n=%d rule=%s: %d rings: %s" % (a, n, rule, len(meta), hist))
