"""Right-jumps-only words (potential rule) on tight rings with a cramped stretch.

Ring: the pattern C L B A (right-movers with h = 1, 2, 2, gaps 1, 0, 0 going right) repeated m times, then k
further right-movers, all completions with tight gaps, 3 | b and even sum of h.  The ring need not be balanced.
For every ring jonly.exe (mode 0: all orders) decides whether a right-jumps-only word obeying the potential rule
exists.     usage: cramped_test.py m k [maxrings] [maxnodes] [bmin]"""
import itertools, subprocess, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/jonly.exe"
m = int(sys.argv[1]); k = int(sys.argv[2])
maxr = int(sys.argv[3]) if len(sys.argv) > 3 else 200
maxnodes = sys.argv[4] if len(sys.argv) > 4 else "20000000"
bmin = int(sys.argv[5]) if len(sys.argv) > 5 else 0
a = 3 * m + k
pre_h = [1, 2, 2] * m
pre_g = [1, 0, 0] * m
rings = []
for hk in itertools.product((1, 2), repeat=k):
    h = pre_h + list(hk)
    if sum(h) % 2:
        continue
    rngs = [range(max(0, h[(i + 1) % a] - h[i]), h[(i + 1) % a] + 1) for i in range(3 * m - 1, a)]
    for gk in itertools.product(*rngs):
        g = pre_g[:3 * m - 1] + list(gk)
        if any(not (max(0, h[(i + 1) % a] - h[i]) <= g[i] <= h[(i + 1) % a]) for i in range(a)):
            continue
        b = sum(g)
        if b % 3 or b < bmin:
            continue
        rings.append((h, g))
by_n = {}
for h, g in rings:
    by_n.setdefault(a + sum(g), []).append((h, g))
for n in sorted(by_n):
    lst = by_n[n][:maxr]
    b = n - a
    lines = []; meta = []
    for h, g in lst:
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
        left = [p for p in range(n) if word[p] == "L"]
        lines.append(",".join(map(str, arr)) + " " + " ".join(map(str, left)))
        meta.append((h, g))
    if not lines:
        continue
    out = subprocess.run([EXE, str(n), "0", maxnodes], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
    stats = {}; shown = 0
    for (h, g), ln in zip(meta, out.splitlines()):
        key = "found" if "FOUND" in ln else ("limit" if "LIMIT" in ln else "none")
        stats[key] = stats.get(key, 0) + 1
        if key != "found" and shown < 4:
            shown += 1
            print("   %s: h=%s g=%s   %s" % (key, h, g, ln.strip()[:70]))
    print("m=%d k=%d a=%d b=%d n=%d: %d of %d rings tested: %s" % (m, k, a, b, n, len(meta), len(by_n[n]), stats))
    sys.stdout.flush()
