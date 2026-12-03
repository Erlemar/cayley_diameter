"""Write the valid tight rings (3 | b, even sum of h, minimal lift) of a ring file, one per line.
usage: valid_rings.py a ringfile [maxrings]"""
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
a = int(sys.argv[1]); path = sys.argv[2]; maxr = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
cnt = 0
for line in open(path, encoding="utf-8"):
    v = [int(x) for x in line.split()]
    if len(v) != 2 * a:
        continue
    h, g = v[0::2], v[1::2]
    b = sum(g); n = a + b
    if b % 3 or sum(h) % 2:
        continue
    gg.N, gg.A, gg.B = n, a, b
    word = "L" * g[a - 1]
    for i in range(a):
        word += "R"
        if i < a - 1:
            word += "L" * g[i]
    res = gg.build(word, h)
    if res is None or gg.lmin(res[0]) != a * b - sum(h):
        continue
    print(line.strip()); cnt += 1
    if cnt >= maxr:
        break
