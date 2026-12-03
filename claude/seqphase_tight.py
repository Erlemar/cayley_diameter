"""Feed the valid tight rings to seqphase.exe.   usage: seqphase_tight.py a ringfile Kmax [maxrings] [maxstates] [verbose]"""
import subprocess, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/seqphase.exe"
a = int(sys.argv[1]); path = sys.argv[2]; kmax = sys.argv[3]
maxr = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 9
maxstates = sys.argv[5] if len(sys.argv) > 5 else "2000000"
verbose = sys.argv[6] if len(sys.argv) > 6 else "0"
wall = sys.argv[7] if len(sys.argv) > 7 else "0"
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
out = subprocess.run([EXE, str(n), kmax, maxstates, verbose, wall, (sys.argv[8] if len(sys.argv) > 8 else "1"), (sys.argv[9] if len(sys.argv) > 9 else "1"), (sys.argv[10] if len(sys.argv) > 10 else "0")], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
orig = {}
for ln in out.splitlines():
    if ln.startswith("ring ") and "NONE" in ln:
        i = int(ln.split()[1].rstrip(":")) - 1
        print("%s  h=%s g=%s" % (ln, meta[i][0], meta[i][1]))
    elif ln.startswith("ring "):
        k = int(ln.split("origins=")[1].split()[0])
        orig[k] = orig.get(k, 0) + 1
    else:
        print(ln)
if orig:
    print("number of working origins -> rings: %s" % dict(sorted(orig.items())))
