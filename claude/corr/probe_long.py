"""Probe of longer windows on the corrected stream, without enumerating them.
(1) Is every place of the periodic word bad at window length N?  (2) Share of bad windows among random N-letter
extensions of the bad 14-letter windows (every 10-letter factor in the allowed list).
usage: probe_long.py faillist allowed10 c14 mask T word samples N1 N2 ..."""
import sys, os, random
sys.path.insert(0, "/home/and-l/")
import seam_lib4
FAIL, ALLOWED, C14, MASK, T, WORD, NS = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6], int(sys.argv[7])
LENS = [int(x) for x in sys.argv[8:]]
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
def tight_next(prev2, prev, l):
    if not (G(prev) <= H(l) <= G(prev) + H(prev)): return False
    if not os.environ.get("SEAM_BLOCKS") and prev2 is not None and G(prev2) == 0 and G(prev) == 0 and H(prev2) == H(prev) == H(l): return False
    return True
allowed = set(l.strip() for l in open(ALLOWED, encoding="utf-8") if l.strip())
seamcache = {}
def seams_of(w10):
    if w10 in seamcache: return seamcache[w10]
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
# (1) the periodic word
p = len(WORD); inf = WORD * 20
for N in LENS:
    res = [place_bad(inf[i:i + N]) for i in range(p)]
    print("word %s, window length %d: bad places %d of %d" % (WORD, N, sum(res), p))
# longest failing context, to know at which length nothing changes any more
mx = max((len(c) for F in fail.values() for c in F), default=0)
print("longest failing context: %d letters; a window of 2 + 8 + %d = %d letters decides every seam" % (mx, mx, 10 + mx)); sys.stdout.flush()
# (2) random extensions of bad 14-letter windows
random.seed(1)
size = os.path.getsize(C14); base = []
with open(C14, "rb") as f:
    while len(base) < NS:
        f.seek(random.randrange(0, size - 40)); f.readline(); w = f.readline().strip().decode()
        if len(w) == 14: base.append(w)
for N in LENS:
    if N <= 14: continue
    tot = 0; bad = 0; allbad = 0
    for w in base:
        x = w; ok = True
        while len(x) < N:
            cand = [l for l in letters if tight_next(int(x[-2]), int(x[-1]), l) and (x[-9:] + str(l)) in allowed]
            if not cand: ok = False; break
            x += str(random.choice(cand))
        if not ok: continue
        tot += 1
        b = place_bad(x); bad += b
    print("window length %d: random extensions %d, first place bad in %d (%.4f)" % (N, tot, bad, bad / max(tot, 1))); sys.stdout.flush()
