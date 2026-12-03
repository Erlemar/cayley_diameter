"""Targeted sample of adjacent-edge descriptions that FAIL the complementary rule with a finite left price, retested
with EXACT restricted-tiling rows at all three cuts of the circle M a M b M c M U M V M W.
Sampling (not uniform over failures; stated so the numbers are not read as a census):
  path (a, b, c): uniform among two-edge paths whose either-flag prices (q1, q2) equal the stratum;
  U, W: uniform among simple gaps with p0 >= 0 or p1 >= 0 or no price;   V: uniform among all simple gaps;
  kept if (U, V), (V, W) are non-residual, the total fiber is (0,0) or (3,0), and the rule of entry 58 fails.
Retest: for each cut, exact menu rows of both three-gap halves and Codex's compatible() at target 3
(some split i + j = 3 with a wide tile on at least one side, price sum <= allowance).
usage: sample_survivors.py DIR profiles.tsv seed stratum_q samples   (stratum_q like 3 or 6)"""
import sys, random, collections
T, PROF, SEED, SQ, NS = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
INF = 63; MIN_D, MAX_D = -6, 9; MIN_P, MAX_P = -15, 21
by_word = collections.defaultdict(list)
for l in open(T + "/paired_marked_gap_charts.txt", encoding="utf-8"):
    p = l.split(); w, off, pr = p[0], int(p[1]), int(p[2])
    q = sum(0 if c == "M" else (2 if c == "B" else 1) for c in w)
    by_word[w].append((off - q, pr, off >= 3))
maxlen = max(len(w) for w in by_word)
memo = {}
def menu(word):
    r = memo.get(word)
    if r is not None: return r
    n = len(word); dp = [dict() for _ in range(n + 1)]; dp[0][(0, 0)] = 0
    for i in range(n):
        if not dp[i]: continue
        for j in range(i + 1, min(n, i + maxlen) + 1):
            ts = by_word.get(word[i:j])
            if not ts: continue
            for (k, w), old in dp[i].items():
                for dl, pr, wd in ts:
                    nk = k + dl
                    if nk < MIN_D or nk > MAX_D: continue
                    c = max(MIN_P, old + pr)
                    if c > MAX_P: continue
                    key = (nk, 1 if (w or wd) else 0)
                    if c < dp[j].get(key, INF): dp[j][key] = c
    if len(memo) < 400000: memo[word] = dp[n]
    return dp[n]
def at(m, d): return min(m.get((d, 0), INF), m.get((d, 1), INF))
def compatible(l, r, cap):
    for i in range(MIN_D, MAX_D + 1):
        j = 3 - i
        if j < MIN_D or j > MAX_D: continue
        lw = l.get((i, 1), INF); ln = l.get((i, 0), INF); rw = r.get((j, 1), INF); rn = r.get((j, 0), INF)
        if lw != INF and min(rw, rn) != INF and lw + min(rw, rn) <= cap: return True
        if ln != INF and rw != INF and ln + rw <= cap: return True
    return False
def fib(w): return (w.count("A") % 6, (w.count("B") + 2 * w.count("C")) % 3)
def runs(w):
    r = 0; prev = "A"
    for c in w:
        if c != "A" and prev == "A": r += 1
        prev = c
    return r
gaps = []
def rec(path, a, d, seen):
    gaps.append(path)
    for ch in "ABC":
        na = (a + (ch == "A")) % 6; nd = (d + (ch == "B") + 2 * (ch == "C")) % 3; bit = 1 << (3 * na + nd)
        if seen & bit: continue
        rec(path + ch, na, nd, seen | bit)
rec("", 0, 0, 1)
poor = [g for g in gaps if at(menu("M" + g), 0) >= 0 or at(menu("M" + g), 1) >= 0]
pl = lambda g: "" if g == "_" else g
paths = []
for l in open(PROF, encoding="utf-8"):
    p = l.split("\t"); q1 = min(int(p[3]), int(p[4])); q2 = min(int(p[5]), int(p[6]))
    if q1 == SQ and q2 == SQ: paths.append((pl(p[0]), pl(p[1]), pl(p[2])))
rnd = random.Random(SEED); kept = 0; tried = 0; res = collections.Counter(); surv = []
def add(x, y): return INF if x == INF or y == INF else max(MIN_P, x + y)
while kept < NS and tried < 40000000:
    tried += 1
    a, b, c = rnd.choice(paths); U = rnd.choice(poor); W = rnd.choice(poor); V = rnd.choice(gaps)
    f = fib(a + b + c + U + V + W)
    if f == (0, 0): cap = 0
    elif f == (3, 0): cap = 3
    else: continue
    vuv = menu("M" + U + "M" + V).get((1, 1), INF); vvw = menu("M" + V + "M" + W).get((1, 1), INF)
    if vuv > 0 or vvw > 0: continue
    mu, mw = menu("M" + U), menu("M" + W)
    P1 = min(add(vuv, at(mw, 0)), add(at(mu, 0), vvw)); P2 = min(add(vuv, at(mw, 1)), add(at(mu, 1), vvw))
    if (P1 != INF and SQ + P1 <= cap) or (P2 != INF and SQ + P2 <= cap): continue
    kept += 1; g = [a, b, c, U, V, W]
    ok = []
    for cut in range(3):
        h = g[cut:] + g[:cut]
        l = menu("M" + "M".join(h[:3])); r = menu("M" + "M".join(h[3:]))
        ok.append(compatible(l, r, cap) or compatible(r, l, cap))
    key = "pass exact cut 0" if ok[0] else ("pass exact cut 1 or 2" if (ok[1] or ok[2]) else "SURVIVES all three exact cuts")
    res[key] += 1
    if not any(ok): surv.append((" ".join(x or "_" for x in g), cap, sum(runs(x) for x in g), sum(1 for x in g if runs(x) < 3)))
print("stratum q1 = q2 = %d: paths %d, poor end gaps %d; draws %d, rule-failing sample %d: %s" % (SQ, len(paths), len(poor), tried, kept, sorted(res.items())))
for s in surv[:400]: print("SURV\t%s\tallowance %d\truns %d\tsparse %d" % s)
