"""For tight rings that the chunk parser rejects: are they valid minimal lifts, and what does the full search say?
usage: chunks_check_valid.py a ringfile maxm"""
import subprocess, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
import chunks
a = int(sys.argv[1]); path = sys.argv[2]; maxm = int(sys.argv[3])
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/sweep_depth.exe"
stats = {}
for line in open(path, encoding="utf-8"):
    v = [int(t) for t in line.split()]
    if len(v) != 2 * a:
        continue
    h, g = v[0::2], v[1::2]
    if sum(h) % 2:
        continue
    b = sum(g); n = a + b
    gg.N, gg.A, gg.B = n, a, b
    word = "L" * g[a - 1]
    for i in range(a):
        word += "R"
        if i < a - 1:
            word += "L" * g[i]
    res = gg.build(word, h)
    valid = res is not None and gg.lmin(res[0]) == a * b - sum(h) and b % 3 == 0
    parsed = chunks.parse_ring(h, g, maxm) is not None
    key = ("valid" if valid else "not a minimal lift", "parsed" if parsed else "NOT parsed")
    stats[key] = stats.get(key, 0) + 1
    if valid and not parsed:
        arr = res[0]
        left = [p for p in range(n) if word[p] == "L"]
        out = subprocess.run([EXE, str(n), "14", "3000000"], input=",".join(map(str, arr)) + " " + " ".join(map(str, left)) + "\n",
                             capture_output=True, text=True).stdout.strip()
        print("   valid, not parsed: h=%s g=%s   %s" % (h, g, out[:100]))
for k in sorted(stats):
    print(k, stats[k])
