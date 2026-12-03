"""Periodic rings that stay all-bad with fully decided windows (corrected stream).
For every cyclic tight word of period p <= PMAX with mean g >= MINMEAN: the ring word^k (k large) is all-bad when at
every place the 10-letter window is in the round 0 list of bad words and the round 1 place is bad for the window of
N letters (N = 20 decides every seam: 2 + 8 + longest failing context 10).  Prints, per period, the number of
all-bad cyclic words and the largest mean g.  A lower bound for what any covering with these seams can certify.
usage: probe_periodic.py faillist allowed10 mask T N PMAX MINNUM MINDEN"""
import sys, os
sys.path.insert(0, "/home/and-l/")
import seam_lib4
FAIL, ALLOWED, MASK, T, N, PMAX, MN, MD = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8])
seam_lib4.T = T; GUARD = 2; MAXK = 6
fail = {}
for line in open(FAIL, encoding="utf-8"):
    if ":" not in line: continue
    left, right = line.split(":")
    f = left.split()
    if len(f) < 8: continue
    key = (int(f[0]), int(f[1]), int(f[2]), f[3], int(f[4]), int(f[7]))
    fail[key] = sorted(set("" if c[:-1] == "-" else c[:-1] for c in right.split()))
print("seams in the list %d" % len(fail)); sys.stdout.flush()
def H(l): return l // 3 + 1
def G(l): return l % 3
letters = [l for l in range(6) if (MASK >> l) & 1]
BLK = bool(os.environ.get("SEAM_BLOCKS"))
def tight_next(prev2, prev, l):
    if not (G(prev) <= H(l) <= G(prev) + H(prev)): return False
    if not BLK and prev2 is not None and G(prev2) == 0 and G(prev) == 0 and H(prev2) == H(prev) == H(l): return False
    return True
allowed = set(l.strip() for l in open(ALLOWED, encoding="utf-8") if l.strip())
seamcache = {}
def seams_of(w10):
    r = seamcache.get(w10)
    if r is not None: return r
    let = [int(c) for c in w10]
    ga = G(let[0]); ha = H(let[0]); hq, gq = H(let[1]), G(let[1])
    rest = [(H(x), G(x)) for x in let[2:]]
    out = []
    for off in range(T):
        reg = seam_lib4.closing_region(ga, hq, gq, rest, off, maxK=MAXK, ha=ha)
        if reg is None or reg["K"] + GUARD > len(rest): continue
        K = reg["K"] + GUARD; wide = 1 if reg["wide"] else 0
        out.append((K, fail.get((ga, hq, gq, w10[2:2 + K], off, wide))))
    seamcache[w10] = out
    return out
def place_bad(w):
    for (K, F) in seams_of(w[:10]):
        if F is None: continue
        cont = w[2 + K:]; ok = True
        for c in F:
            if cont.startswith(c) or c.startswith(cont): ok = False; break
        if ok: return False
    return True
def all_bad(word):
    p = len(word); inf = word * (N // p + 3)
    for i in range(p):
        if inf[i:i + 10] not in allowed: return False
    for i in range(p):
        if not place_bad(inf[i:i + N]): return False
    return True
best_overall = (0, 1, "")
for p in range(1, PMAX + 1):
    found = {}; cand = [0]
    def rec(w, gs):
        k = len(w)
        if k == p:
            if gs * MD < MN * p: return
            a, b, c = int(w[-2]) if p >= 2 else int(w[-1]), int(w[-1]), int(w[0])
            if not tight_next(a, b, c): return
            if p >= 2 and not tight_next(b, c, int(w[1])): return
            m = min(w[i:] + w[:i] for i in range(p))
            if m != w: return                      # one rotation only
            cand[0] += 1
            if all_bad(w): found[w] = gs
            return
        if (gs + 2 * (p - k)) * MD < MN * p: return     # cannot reach the mean any more
        p2 = int(w[-2]) if k >= 2 else None; p1 = int(w[-1])
        for l in letters:
            if tight_next(p2, p1, l): rec(w + str(l), gs + G(l))
    for l in letters: rec(str(l), G(l))
    if found:
        mx = max(found.values()); ex = sorted(w for w in found if found[w] == mx)[:4]
        print("period %d: candidates %d, all-bad %d, largest mean %d/%d = %.4f, e.g. %s" % (p, cand[0], len(found), mx, p, mx / p, " ".join(ex)))
        if mx * best_overall[1] > best_overall[0] * p: best_overall = (mx, p, ex[0])
    else:
        print("period %d: candidates %d, all-bad 0" % (p, cand[0]))
    sys.stdout.flush()
print("largest mean of an all-bad periodic ring with period at most %d: %d/%d (%s)" % (PMAX, best_overall[0], best_overall[1], best_overall[2]))
