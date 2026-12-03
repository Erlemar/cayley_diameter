"""Sequential start phases with several laps on rings with a cramped stretch (no minimality check).
usage: seq_laps.py m k K laps [maxrings] [maxstates] [bmin]
Builds the rings of cramped_test.py (m periods of C L B A, k further right-movers) and runs seqphase.exe with
window K and the given number of laps."""
import itertools, subprocess, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/seqphase.exe"
m = int(sys.argv[1]); k = int(sys.argv[2]); K = sys.argv[3]; laps = sys.argv[4]
maxr = int(sys.argv[5]) if len(sys.argv) > 5 else 50
maxstates = sys.argv[6] if len(sys.argv) > 6 else "3000000"
bmin = int(sys.argv[7]) if len(sys.argv) > 7 else 9
a = 3 * m + k
pre_h = [1, 2, 2] * m
pre_g = [1, 0, 0] * m
by_n = {}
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
        by_n.setdefault(a + b, []).append((h, g))
for n in sorted(by_n):
    b = n - a
    lines = []; meta = []
    for h, g in by_n[n][:maxr]:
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
    out = subprocess.run([EXE, str(n), K, maxstates, "1", "0", K, laps], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
    print("m=%d k=%d a=%d b=%d n=%d, window %s, laps %s:" % (m, k, a, b, n, K, laps))
    for ln in out.splitlines():
        if ln.startswith("ring "):
            i = int(ln.split()[1].rstrip(":")) - 1
            print("   %s   g=%s" % (ln, meta[i][1][3 * m - 1:]))
        else:
            print("   " + ln)
    sys.stdout.flush()
