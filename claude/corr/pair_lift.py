"""Paired half-turn x_n (n = 2t): can a child word for x_(n-6) be lifted with its live swaps in the same order?
x_n: site 2j holds label 2j+1+t, site 2j+1 holds label 2j+t.  Minimum lift: even-site tokens move t-1 to the left,
odd-site tokens t-1 to the right.  Tokens are named by their starting site.  A state is the integer lift P.
Lower bound for the rest of a word: affine inversions between P and the target lift, three per move.
Child: remove the position pairs (2i, 2i+1), i = 0, 1, 2; the live tokens in cyclic order form x_(n-6).
Step 1: find child words (shortest, optionally longer) by depth-first search with that bound.
Step 2: for each rotation s of the child word around the ring, search a parent word of length J + extra whose
        live-live exchanges are exactly the child's, in order.
usage: pair_lift.py t extra_min extra_max [nwords=3] [seed=1] [child_extra=0] [node limit=2000000]"""
import sys, random
t = int(sys.argv[1]); EMIN, EMAX = int(sys.argv[2]), int(sys.argv[3])
NW = int(sys.argv[4]) if len(sys.argv) > 4 else 3
rnd = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
CEX = int(sys.argv[6]) if len(sys.argv) > 6 else 0
LIMIT = int(sys.argv[7]) if len(sys.argv) > 7 else 2000000
def make(tt):
    n = 2 * tt
    start = list(range(n))
    target = [s - (tt - 1) if s % 2 == 0 else s + (tt - 1) for s in range(n)]
    return n, start, target
def deficit(P, T, n, sel=None):
    d = 0; m = len(P)
    for a in range(m):
        for b in range(a + 1, m):
            if sel is not None and not (sel[a] or sel[b]): continue
            d += abs((P[a] - P[b]) // n - (T[a] - T[b]) // n)
    return d
def moves(P, n):
    """all moves: (pivot, passed tokens in order, direction, new P)"""
    at = {}
    for tok, p in enumerate(P): at[p % n] = tok
    out = []
    for w in range(n):
        toks = [at[(w + k) % n] for k in range(4)]
        Q = list(P); Q[toks[0]] += 3
        for k in (1, 2, 3): Q[toks[k]] -= 1
        out.append((toks[0], toks[1:], 1, tuple(Q)))
        Q = list(P); Q[toks[3]] -= 3
        for k in (0, 1, 2): Q[toks[k]] += 1
        out.append((toks[3], [toks[2], toks[1], toks[0]], -1, tuple(Q)))
    return out
# ---------- step 1: child words
tc = t - 3; m, cs, cT = make(tc)
def child_words(J, want):
    found = []; failed = {}; nodes = [0]
    def dfs(P, r, path):
        if len(found) >= want or nodes[0] > LIMIT: return
        nodes[0] += 1
        d = deficit(P, cT, m)
        if d == 0 and r == 0: found.append(list(path)); return
        if 3 * r < d: return
        if failed.get(P, -1) >= r and want == 1: return
        mv = moves(P, m); rnd.shuffle(mv)
        mv.sort(key=lambda x: deficit(x[3], cT, m))
        for piv, passed, dr, Q in mv:
            path.append((piv, tuple(passed), dr)); dfs(Q, r - 1, path); path.pop()
            if len(found) >= want: return
        failed[P] = max(failed.get(P, -1), r)
    dfs(tuple(cs), J, [])
    return found, nodes[0]
d0 = deficit(tuple(cs), cT, m); J0 = (d0 + 2) // 3
if J0 % 2: J0 += 1
words = []; J = J0
while not words and J <= J0 + 8:
    words, nd = child_words(J, 1);
    if not words: J += 2
Jmin = J
print("child t' = %d, sites %d, crossings %d, shortest word found: %d moves" % (tc, m, d0, Jmin)); sys.stdout.flush()
allw = []
if NW >= 1000:
    allw, nd = child_words(Jmin + CEX, NW)      # all words (no memo is used when want > 1)
    print("enumeration nodes %d, limit hit: %s" % (nd, nd > LIMIT))
else:
    for i in range(NW):
        w, nd = child_words(Jmin + CEX, 1)
        if w and w[0] not in allw: allw.append(w[0])
print("child words to lift: %d (length %d)" % (len(allw), Jmin + CEX)); sys.stdout.flush()
# ---------- step 2: lifts
n, ps, pT = make(t)
marked = [s < 6 for s in range(n)]
live = [s for s in range(n) if s >= 6]
def lift(word, s, extra):
    # child token c (child start site) is the live token live[(c + 2 s) mod m]
    name = lambda c: live[(c + 2 * s) % m]
    trace = []
    for piv, passed, dr in word:
        for v in passed: trace.append((name(piv), name(v), dr))
    L = len(word) + extra; nodes = [0]; failed = {}; res = [None]
    def dfs(P, q, r, path):
        if res[0] is not None or nodes[0] > LIMIT: return
        nodes[0] += 1
        dm = deficit(P, pT, n, marked)
        if 3 * r < (len(trace) - q) + dm: return
        if r == 0:
            if q == len(trace) and deficit(P, pT, n) == 0: res[0] = list(path)
            return
        key = (P, q)
        if failed.get(key, -1) >= r: return
        cand = []
        for piv, passed, dr, Q in moves(P, n):
            q2 = q; ok = True
            for v in passed:
                if not marked[piv] and not marked[v]:
                    if q2 < len(trace) and trace[q2] == (piv, v, dr): q2 += 1
                    else: ok = False; break
            if ok: cand.append((deficit(Q, pT, n, marked) - 3 * (q2 - q) // 1, piv, dr, Q, q2))
        cand.sort(key=lambda x: x[0])
        for _, piv, dr, Q, q2 in cand:
            path.append((piv, dr)); dfs(Q, q2, r - 1, path); path.pop()
            if res[0] is not None: return
        failed[key] = r
    dfs(tuple(ps), 0, L, [])
    return res[0], nodes[0]
import os
DUMP = open(os.environ["PL_DUMP"], "w", encoding="utf-8") if os.environ.get("PL_DUMP") else None
hist = {}; unk = 0
for wi, word in enumerate(allw):
    line = []
    for s in range(tc):
        got = None
        for extra in range(EMIN, EMAX + 1, 2):
            r, nd = lift(word, s, extra)
            if r is not None: got = extra; break
            if nd > LIMIT: got = "?"; unk += 1; break
        line.append("-" if got is None else str(got))
    best = min([int(x) for x in line if x not in "-?"] or [99]); hist[best] = hist.get(best, 0) + 1
    if DUMP: DUMP.write("%d | %s | %s\n" % (best, " ".join(line), " ".join("%d%s:%s" % (pv, ">" if dr > 0 else "<", ",".join(map(str, ps_))) for pv, ps_, dr in word)))
    if len(allw) <= 12: print("word %d: least extra moves by rotation s = 0 .. %d: %s   (perfect would be n - 4 = %d)" % (wi, tc - 1, " ".join(line), n - 4)); sys.stdout.flush()
print("words %d; best extra over rotations : number of words: %s; unknown entries: %d" % (len(allw), sorted(hist.items()), unk))
