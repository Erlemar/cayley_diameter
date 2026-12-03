"""Where do the moves of type (a) sit in the right-jumps-only words of tight rings?
usage: jonly_words.py a ringfile [maxrings]"""
import subprocess, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/jonly.exe"
a = int(sys.argv[1]); path = sys.argv[2]
maxr = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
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
    meta.append((h, g, n, word))
    if len(lines) >= maxr:
        break
n = meta[0][2]
out = subprocess.run([EXE, str(n), "0", "3000000"], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
prof = {}
for (h, g, _n, word), ln in zip(meta, out.splitlines()):
    if "word:" not in ln:
        continue
    w = ln.split("word:")[1].split()
    T = len(w)
    pos = [i for i, m in enumerate(w) if m.endswith("*")]
    # classify each type (a) move as early (first third), middle, late (last third)
    key = tuple(sorted(("S" if i < T / 3 else ("E" if i >= 2 * T / 3 else "M")) for i in pos))
    prof[key] = prof.get(key, 0) + 1
    if len(prof) <= 6 and prof[key] == 1:
        print("  h=%s g=%s  %s" % (h, g, " ".join(w)))
print("profiles of type (a) positions (S = first third of the word, M = middle, E = last third):")
for k in sorted(prof, key=lambda k: -prof[k]):
    print("   %s : %d" % ("".join(k), prof[k]))
