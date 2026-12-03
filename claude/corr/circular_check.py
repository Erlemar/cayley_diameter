"""Circular test of single six-gap descriptions, as ChartTable::circular in six_swap_transfer.cpp: the whole circle
word is rotated to start at every letter and tiled linearly; it passes if some rotation has price <= allowance at
discrepancy 3 with a wide tile.  usage: circular_check.py charts.txt.gz "a b c U V W" allowance [...more pairs]"""
import sys, gzip, collections
INF = 63; MIN_D, MAX_D = -6, 9; MIN_P, MAX_P = -15, 21
by_word = collections.defaultdict(list)
for l in gzip.open(sys.argv[1], "rt", encoding="utf-8"):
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
args = sys.argv[2:]
for desc, cap in zip(args[0::2], args[1::2]):
    cap = int(cap); g = [("" if x == "_" else x) for x in desc.split()]
    word = "".join("M" + x for x in g); best = INF; bestk = None; any_d = {}
    for k in range(len(word)):
        m = menu(word[k:] + word[:k]); p = m.get((3, 1), INF)
        if p < best: best, bestk = p, k
        for (d, w), v in m.items():
            if v < any_d.get((d, w), INF): any_d[(d, w)] = v
    print("%s | circle word %s (%d letters) | allowance %d | best wide price at discrepancy 3 over all rotations: %s%s | %s" % (
        desc, word, len(word), cap, "none" if best == INF else best, "" if bestk is None else " (rotation %d)" % bestk,
        "PASS" if best <= cap else "FAIL the circular test"))
    print("   best price by (discrepancy, wide) over all rotations: %s" % sorted(any_d.items()))
