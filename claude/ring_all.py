"""All lifts without same-type crossings with a right-movers and b left-movers (any skips h_i >= 0, any gaps),
up to rotation, and the exhaustive right-jump search (jonly.exe, potential rule) on each.
A lift is a cyclic sequence (h_i, g_i), right-movers in position order, g_i = left-movers after right-mover i,
with h_(i+1) <= g_i + h_i and h_i < b.  Reported by class: tight / not tight, and for the lifts without a word
whether another lift without same-type crossings of the same permutation (up to rotation) has one.
usage: ring_all.py a b [maxnodes]"""
import subprocess
import sys
from collections import defaultdict
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapreal as lr
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/jonly.exe"
a = int(sys.argv[1]); b = int(sys.argv[2]); maxnodes = sys.argv[3] if len(sys.argv) > 3 else "3000000"
n = a + b
rings = []
def comps(k, total):
    if k == 1:
        yield (total,)
        return
    for x in range(total + 1):
        for rest in comps(k - 1, total - x):
            yield (x,) + rest
seen = set()
for g in comps(a, b):
    # h sequences with h[(i+1) % a] <= g[i] + h[i]
    def rec(i, h):
        if i == a:
            if h[0] <= g[a - 1] + h[a - 1]:
                key = tuple(zip(h, g))
                rots = [key[r:] + key[:r] for r in range(a)]
                m = min(rots)
                if m not in seen:
                    seen.add(m)
                    rings.append((tuple(h), g))
            return
        lo = 0; hi = min(b - 1, g[i - 1] + h[i - 1]) if i > 0 else b - 1
        for x in range(lo, hi + 1):
            rec(i + 1, h + [x])
    rec(0, [])
print("a=%d b=%d: lifts without same-type crossings (up to rotation): %d" % (a, b, len(rings)))
lines = []; meta = []
for h, g in rings:
    psi = sum(x % 3 for x in h) if b % 3 == 0 else sum((x - b) % 3 for x in h)
    try:
        R = lr.Real(list(h), list(g))
    except ValueError:
        continue
    arr = [R.t[p] % n for p in range(n)]
    left = [p for p in range(n) if R.t[p] < p]
    # canonical form of the permutation up to rotation of the positions
    best = None
    for r in range(n):
        cand = tuple((arr[(p + r) % n] - r) % n for p in range(n))
        if best is None or cand < best:
            best = cand
    lines.append(",".join(map(str, arr)) + " " + " ".join(map(str, left)))
    tight = all(x in (1, 2) for x in h) and all(g[i] <= h[(i + 1) % a] <= g[i] + h[i] for i in range(a))
    meta.append((h, g, psi, best, tight))
out = subprocess.run([EXE, str(n), "0", maxnodes], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout.splitlines()
stat = defaultdict(int); byperm = defaultdict(list)
for (h, g, psi, perm, tight), ln in zip(meta, out):
    res = "found" if "FOUND" in ln else ("limit" if "LIMIT" in ln else "none")
    byperm[perm].append((h, g, psi, res, tight))
    stat[("tight" if tight else "not tight", "even" if psi % 2 == 0 else "odd", res)] += 1
for k in sorted(stat):
    print("   %-10s Psi %-4s %-5s : %d" % (k[0], k[1], k[2], stat[k]))
# permutations: even-Psi lifts only
nperm = 0; ok = 0; bad = []
for perm, lst in byperm.items():
    ev = [x for x in lst if x[2] % 2 == 0]
    if not ev:
        continue
    nperm += 1
    if any(x[3] == "found" for x in ev):
        ok += 1
    else:
        bad.append(lst)
print("permutations (up to rotation) with a lift of even Psi: %d; some such lift has a right-jump word: %d; none: %d" % (nperm, ok, len(bad)))
for lst in bad[:10]:
    h, g, psi, res, tight = lst[0]
    print("   no word: h=%s g=%s Psi=%d (%d lifts)" % (list(h), list(g), psi, len(lst)))
