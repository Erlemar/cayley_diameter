"""Single-gap prices p0, p1 (menu(M x) at discrepancy 0 and 1, either flag) over the 34,484 vertex-simple gaps,
with run counts.  The right half of the complementary rule fails only when U and W both have poor p0 / p1, so
this table describes the complements that the rule cannot pay for.  usage: single_gap_prices.py DIR"""
import sys, collections
T = sys.argv[1]; INF = 63; MIN_D, MAX_D = -6, 9; MIN_P, MAX_P = -15, 21
by_word = collections.defaultdict(list)
for l in open(T + "/paired_marked_gap_charts.txt", encoding="utf-8"):
    p = l.split(); w, off, pr = p[0], int(p[1]), int(p[2])
    q = sum(0 if c == "M" else (2 if c == "B" else 1) for c in w)
    by_word[w].append((off - q, pr, off >= 3))
maxlen = max(len(w) for w in by_word)
def menu(word):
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
    return dp[n]
gaps = []
def rec(path, a, d, seen):
    gaps.append(path)
    for ch in "ABC":
        na = (a + (ch == "A")) % 6; nd = (d + (ch == "B") + 2 * (ch == "C")) % 3; bit = 1 << (3 * na + nd)
        if seen & bit: continue
        rec(path + ch, na, nd, seen | bit)
rec("", 0, 0, 1)
assert len(gaps) == 34484
def runs(w):
    r = 0; prev = "A"
    for c in w:
        if c != "A" and prev == "A": r += 1
        prev = c
    return r
H = collections.Counter(); ex = {}; HR = collections.Counter()
for g in gaps:
    m = menu("M" + g)
    p0 = min(m.get((0, 0), INF), m.get((0, 1), INF)); p1 = min(m.get((1, 0), INF), m.get((1, 1), INF))
    H[(p0, p1)] += 1; HR[(p0, p1, runs(g))] += 1
    if (p0, p1) not in ex or len(g) < len(ex[(p0, p1)]): ex[(p0, p1)] = g
print("p0\tp1\tgaps\tshortest example (63 = none, _ = empty)")
for k in sorted(H): print("%d\t%d\t%d\t%s" % (k[0], k[1], H[k], ex[k] or "_"))
print("gaps with p0 > 0 or none: %d; with p1 > 0 or none: %d; with both: %d" % (
    sum(v for k, v in H.items() if k[0] > 0), sum(v for k, v in H.items() if k[1] > 0), sum(v for k, v in H.items() if k[0] > 0 and k[1] > 0)))
print("by runs, gaps with p0 > 0 and p1 > 0: %s" % sorted(collections.Counter({r: sum(v for k, v in HR.items() if k[0] > 0 and k[1] > 0 and k[2] == r) for r in range(7)}).items()))
