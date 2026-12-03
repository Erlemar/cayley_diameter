"""Sample of descriptions on the 115 two-edge paths WITHOUT a closed price that fail both shifted seams of entry 60,
retested with exact restricted-tiling rows at all three cuts of M a M b M c M U M V M W.
Sampling: path uniform among the 115; U, V, W uniform among all simple gaps; kept iff (U, V), (V, W) non-residual,
total fiber in H, and seams A and B of seam_shift.cpp both fail (same formulas).  Not a census.
usage: sample_unpriced.py DIR profiles.tsv seed samples"""
import sys, random, collections
T, PROF, SEED, NS = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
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
    if len(memo) < 600000: memo[word] = dp[n]
    return dp[n]
def at(m, d): return min(m.get((d, 0), INF), m.get((d, 1), INF))
def w1(x, y): return menu("M" + x + "M" + y).get((1, 1), INF)
def add(x, y):
    if x == INF or y == INF: return INF
    c = max(MIN_P, x + y); return INF if c > MAX_P else c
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
pl = lambda g: "" if g == "_" else g
paths = []
for l in open(PROF, encoding="utf-8"):
    p = l.split("\t")
    if min(int(p[3]), int(p[4])) == INF and min(int(p[5]), int(p[6])) == INF: paths.append((pl(p[0]), pl(p[1]), pl(p[2])))
assert len(paths) == 115
def passes(L1, L2, R1, R2, cap): return (L2 != INF and R1 != INF and L2 + R1 <= cap) or (L1 != INF and R2 != INF and L1 + R2 <= cap)
rnd = random.Random(SEED); kept = 0; tried = 0; res = collections.Counter(); surv = []
while kept < NS and tried < 60000000:
    tried += 1
    a, b, c = rnd.choice(paths); U = rnd.choice(gaps); V = rnd.choice(gaps); W = rnd.choice(gaps)
    f = fib(a + b + c + U + V + W)
    if f == (0, 0): cap = 0
    elif f == (3, 0): cap = 3
    else: continue
    vuv = w1(U, V); vvw = w1(V, W)
    if vuv > 0 or vvw > 0: continue
    p = lambda x, d: at(menu("M" + x), d)
    mA = menu("M" + b + "M" + c + "M" + U); vWa = w1(W, a)
    okA = passes(at(mA, 1), at(mA, 2), min(add(vvw, p(a, 0)), add(p(V, 0), vWa)), min(add(vvw, p(a, 1)), add(p(V, 1), vWa)), cap)
    if okA: continue
    vcU = w1(c, U); vab = w1(a, b)
    okB = passes(min(add(vcU, p(V, 0)), add(p(c, 0), vuv)), min(add(vcU, p(V, 1)), add(p(c, 1), vuv)),
                 min(add(vWa, p(b, 0)), add(p(W, 0), vab)), min(add(vWa, p(b, 1)), add(p(W, 1), vab)), cap)
    if okB: continue
    kept += 1; g = [a, b, c, U, V, W]; ok = []
    for cut in range(3):
        h = g[cut:] + g[:cut]
        l = menu("M" + "M".join(h[:3])); r = menu("M" + "M".join(h[3:]))
        ok.append(compatible(l, r, cap) or compatible(r, l, cap))
    key = "pass exact cut 1 or 2 (shifted)" if (ok[1] or ok[2]) else "SURVIVES all three exact cuts"
    if ok[0]: key = "pass exact cut 0 (unexpected: left half has no price)"
    res[key] += 1
    if not any(ok): surv.append((" ".join(x or "_" for x in g), cap, sum(runs(x) for x in g), sum(1 for x in g if runs(x) < 3)))
print("unpriced paths: draws %d, sample failing both shifted seams %d: %s" % (tried, kept, sorted(res.items())))
for s in surv[:300]: print("SURV\t%s\tallowance %d\truns %d\tsparse %d" % s)
