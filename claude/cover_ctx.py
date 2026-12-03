"""Covering check that looks at the context behind the seam.
A place q of a ring is GOOD when some seam at q (retyped right-mover R_q, some offset of lambda*) passes for every
function whose context is a beginning of the letters behind the seam (R_(q+K+1), R_(q+K+2), ...).  The closing tester
(SEAM_FAILLIST, stopfirst = 0) lists for every seam the contexts of the functions that do not pass.  A seam that was
not tested counts as failing.  A ring without a good place is a closed walk of BAD long windows; the script lists
what is left after removing the windows that cannot lie on a closed walk.
usage: cover_ctx.py faillist allowed_windows(10 letters, or - for all tight words) mask T N [outfile]
  N = length of the long windows (2 + letters of the longest seam + letters of the longest context that is used)"""
import sys, collections
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.path.insert(0, W)
import seam_lib4
FAIL, ALLOWED, MASK, T, N = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
OUT = sys.argv[6] if len(sys.argv) > 6 else None
seam_lib4.T = T; GUARD = 2; MAXK = 6
fail = {}
for line in open(FAIL, encoding="utf-8"):
    if ":" not in line: continue
    left, right = line.split(":")
    f = left.split()
    if len(f) < 8: continue
    key = (int(f[0]), int(f[1]), int(f[2]), f[3], int(f[4]), int(f[7]))
    fail[key] = sorted(set("" if c[:-1] == "-" else c[:-1] for c in right.split()))
letters = [l for l in range(6) if (MASK >> l) & 1]
def H(l): return l // 3 + 1
def G(l): return l % 3
def tight_next(prev2, prev, l):      # letter l on the right of prev (ring order, left to right): g_prev <= h_l <= g_prev + h_prev
    if not (G(prev) <= H(l) <= G(prev) + H(prev)): return False
    if prev2 is not None and G(prev2) == 0 and G(prev) == 0 and H(prev2) == H(prev) == H(l): return False
    return True
allowed = None; L0 = 10
if ALLOWED != "-":
    allowed = set(l.strip() for l in open(ALLOWED, encoding="utf-8") if l.strip())
    L0 = len(next(iter(allowed))) if allowed else 10      # the language: every factor of L0 letters is in the list
# seams of a place, from its first 10 letters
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
        key = (ga, hq, gq, w10[2:2 + K], off, wide)
        out.append((K, fail.get(key)))      # None: not tested
    seamcache[w10] = out
    return out
def place_bad(w):
    """w: long window (string).  True when no seam of the place at its second letter passes for the letters behind it."""
    for (K, F) in seams_of(w[:10]):
        if F is None: continue
        cont = w[2 + K:]
        ok = True
        for c in F:
            if cont.startswith(c) or c.startswith(cont): ok = False; break
        if ok: return False
    return True
# long windows of the language, depth first; bad ones are kept as edges between (N-1)-letter states
sys.setrecursionlimit(100000)
bad_edges = collections.defaultdict(list); nwin = [0]; nbad = [0]
def ok10(w):      # the last L0 letters form an allowed window
    return allowed is None or w[-L0:] in allowed
def extend(w):
    if len(w) == N:
        nwin[0] += 1
        if place_bad(w):
            nbad[0] += 1; bad_edges[w[:-1]].append(w[1:])
        return
    p2 = int(w[-2]) if len(w) >= 2 else None; p = int(w[-1])
    for l in letters:
        if not tight_next(p2, p, l): continue
        w2 = w + str(l)
        if len(w2) >= L0 and not ok10(w2): continue
        extend(w2)
starts = sorted(allowed) if allowed is not None else None
if starts is None:
    for l in letters: extend(str(l))
else:
    for s in starts:
        if len(s) > N:
            raise SystemExit("N is smaller than the windows of the language")
        extend(s)
print("seams in the list %d; long windows (%d letters) in the language %d, bad %d" % (len(fail), N, nwin[0], nbad[0]))
# remove the windows that cannot lie on a closed walk
succ = {u: set(vs) for u, vs in bad_edges.items()}
pred = collections.defaultdict(set)
for u, vs in succ.items():
    for v in vs: pred[v].add(u)
alive = set(succ) | set(pred)
changed = True
while changed:
    changed = False
    for u in list(alive):
        so = [v for v in succ.get(u, ()) if v in alive]; pi = [v for v in pred.get(u, ()) if v in alive]
        if not so or not pi:
            alive.discard(u); changed = True
left = [(u, v) for u in alive for v in succ.get(u, ()) if v in alive]
print("bad long windows that can lie on a closed walk: %d (states %d)" % (len(left), len(alive)))
if left:
    gs = collections.Counter()
    for u, v in left[:200000]:
        w = u + v[-1]; gs[sum(G(int(c)) for c in w)] += 1
    print("   left-movers in these windows (of %d letters): %s" % (N, sorted(gs.items())))
    print("   examples:", [u + v[-1] for u, v in left[:6]])
if OUT:
    with open(OUT, "w", encoding="utf-8") as fo:
        for u, v in left: fo.write(u + v[-1] + "\n")
