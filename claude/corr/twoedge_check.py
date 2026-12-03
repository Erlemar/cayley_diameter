"""Independent Python re-implementation of the restricted tiling search: (1) reproduces column 3 of Codex's
residual table on every row (word M a M b, discrepancy 1, wide), (2) agrees with the C++ output on a sample of
two-edge paths, (3) replays every witness of the sample: tiles contiguous, words match, deltas sum to d.
Then totals and joint profile over all paths.  usage: twoedge_check.py DIR"""
import sys, random, collections, glob
T = sys.argv[1]; INF = 63; MIN_D, MAX_D = -6, 9; MIN_P, MAX_P = -15, 21
charts = []; by_word = collections.defaultdict(list)
for ln, l in enumerate(open(T + "/paired_marked_gap_charts.txt", encoding="utf-8"), 1):
    p = l.split(); w, off, pr = p[0], int(p[1]), int(p[2])
    q = sum(0 if c == "M" else (2 if c == "B" else 1) for c in w)
    charts.append((w, off - q, pr, off >= 3)); by_word[w].append((off - q, pr, off >= 3, ln))
maxlen = max(len(w) for w in by_word)
def menu(word):
    n = len(word); dp = [dict() for _ in range(n + 1)]; dp[0][(0, 0)] = 0
    for i in range(n):
        if not dp[i]: continue
        for j in range(i + 1, min(n, i + maxlen) + 1):
            ts = by_word.get(word[i:j])
            if not ts: continue
            for (k, w), old in dp[i].items():
                for dl, pr, wd, ln in ts:
                    nk = k + dl
                    if nk < MIN_D or nk > MAX_D: continue
                    c = max(MIN_P, old + pr)
                    if c > MAX_P: continue
                    key = (nk, 1 if (w or wd) else 0)
                    if c < dp[j].get(key, INF): dp[j][key] = c
    return dp[n]
pl = lambda g: "" if g == "_" else g
bad = 0; rows = 0
for l in open(T + "/paired_marked_gap_residual.tsv", encoding="utf-8"):
    a, b, p = l.split(); rows += 1
    if menu("M" + pl(a) + "M" + pl(b)).get((1, 1), INF) != int(p): bad += 1
print("residual rows %d, disagreements with Codex's column 3: %d" % (rows, bad))
random.seed(7); samp = 0; dis = 0; witbad = 0
tot = collections.Counter(); joint = collections.Counter(); n = 0
for f in sorted(glob.glob(T + "/out/shard*.tsv")):
    for l in open(f, encoding="utf-8"):
        a, b, c, p10, p11, p20, p21, w1, w2 = l.rstrip("\n").split("\t"); n += 1
        p10, p11, p20, p21 = int(p10), int(p11), int(p20), int(p21)
        s1 = "ok" if p11 <= 0 else ("pos" if p11 != INF else ("narrow" if p10 != INF else "none"))
        s2 = "ok" if p21 <= 0 else ("pos" if p21 != INF else ("narrow" if p20 != INF else "none"))
        joint[(s1, s2)] += 1; tot[("d1", p11)] += 1; tot[("d2", p21)] += 1
        if random.random() < 0.002:
            samp += 1; word = "M" + pl(a) + "M" + pl(b) + "M" + pl(c); m = menu(word)
            if (m.get((1, 0), INF), m.get((1, 1), INF), m.get((2, 0), INF), m.get((2, 1), INF)) != (p10, p11, p20, p21): dis += 1
            for d, wit, pw, pn in ((1, w1, p11, p10), (2, w2, p21, p20)):
                if wit == "-": continue
                pos = 0; dl = 0; pr = 0; wide = False; ok = True
                for it in wit.split(","):
                    st, ln = map(int, it.split(":")); w, dd, pp, wd = charts[ln - 1]
                    if st != pos or word[pos:pos + len(w)] != w: ok = False; break
                    pos += len(w); dl += dd; pr = max(MIN_P, pr + pp); wide = wide or wd
                target = pw if pw != INF else pn
                if not ok or pos != len(word) or dl != d or pr != target or (pw != INF and not wide): witbad += 1
print("paths %d; sample %d: price disagreements %d, bad witnesses %d" % (n, samp, dis, witbad))
print("joint (d=1, d=2) status: %s" % sorted(joint.items(), key=lambda x: -x[1]))
print("wide price histogram d=1: %s" % sorted((k[1], v) for k, v in tot.items() if k[0] == "d1"))
print("wide price histogram d=2: %s" % sorted((k[1], v) for k, v in tot.items() if k[0] == "d2"))
