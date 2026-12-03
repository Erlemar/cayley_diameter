"""Depth of the start phase on tight rings: least number of right jumps (potential rule) before the sweep lemma
applies.  usage: sweep_depth_tight.py a ringfile maxdepth [maxrings]"""
import subprocess, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/sweep_depth.exe"
a = int(sys.argv[1]); path = sys.argv[2]; maxdepth = sys.argv[3]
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
nop = sys.argv[5] if len(sys.argv) > 5 else "0"
out = subprocess.run([EXE, str(n), maxdepth, "3000000", nop], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
hist = {}; shown = 0
for (h, g, _n), ln in zip(meta, out.splitlines()):
    if ln.startswith("NONE"):
        key = "none"
    else:
        d = int(ln.split("depth=")[1].split()[0]); na = int(ln.split("typeA=")[1].split()[0])
        e = sum(h)
        key = "depth %d" % d if 2 * na == e else "depth %d (typeA %d of %d)" % (d, na, e // 2)
    hist[key] = hist.get(key, 0) + 1
    if (key == "none" or "of" in key) and shown < 6:
        shown += 1
        print("   %s: h=%s g=%s  %s" % (key, h, g, ln.strip()[:90]))
print("a=%d n=%d: %d rings" % (a, n, len(meta)))
for k in sorted(hist, key=lambda x: (len(x), x)):
    print("   %s : %d" % (k, hist[k]))
