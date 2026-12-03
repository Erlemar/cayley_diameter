"""Covering argument for the seam table of seamtest3: does every cyclic tight word over the alphabet contain a place
whose seam is universal?

A place q of a cyclic word of letters (h_i; g_i) has the seams (g_(q-1); letter q; letters q+1..q+K; off) for
off = 0..3, where K is determined by the letters and off as in seam_lib2.closing_region.  The place is GOOD when one
of these seams is universal in the table (tested on at least one function, no failure, nothing undecided).
A cyclic word without a good place is a closed walk in the graph whose vertices are the tight words of WIN letters
(letters q-1 .. q+WIN-2) that are bad at q.

cover_check3: the same for the line of width T (4 or 5).  For width 5 the right-mover before rho* must have need 2.

usage: cover_check3.py tablefile alphabetmask [maxK=6] [guard=0] [T=4]"""
import sys, itertools, os
W = "/home/and-l/"
sys.path.insert(0, W)
import seam_lib4 as seam_lib2
table, MASK = sys.argv[1], int(sys.argv[2])
MAXK = int(sys.argv[3]) if len(sys.argv) > 3 else 6
GUARD = int(sys.argv[4]) if len(sys.argv) > 4 else 0      # further rows that every closing part contains
TT = int(sys.argv[5]) if len(sys.argv) > 5 else 4
ALLOWED = None      # optional: only closed walks through these windows (one window of digits per line)
if len(sys.argv) > 6 and sys.argv[6] != "-":
    ALLOWED = set(tuple(int(ch) for ch in l.strip()) for l in open(sys.argv[6], encoding="utf-8") if l.strip())
OUTFILE = sys.argv[7] if len(sys.argv) > 7 else None      # the bad windows on closed walks are written here
seam_lib2.T = TT
univ = set()
vac = set()
allseams = {}
for line in open(table, encoding="utf-8"):
    left, right = line.split(":")
    flds = left.split()
    ga, hq, gq, let, off, K, tag = flds[:7]
    wide = int(flds[7]) if len(flds) > 7 else 0
    t, p, f, u = map(int, right.split()[:4])
    key = (int(ga), int(hq), int(gq), let, int(off), wide)
    allseams[key] = (t, p, f, u)
    if t > 0 and f == 0 and u == 0:
        univ.add(key)
    if t == 0:
        vac.add(key)
print("seams in the table %d, universal %d, without a function to test %d" % (len(allseams), len(univ), len(vac)))
letters = [l for l in range(6) if (MASK >> l) & 1]


def tight_pair(left, right):
    """right-mover with letter `left` stands on the left of one with letter `right`"""
    h, g = left // 3 + 1, left % 3
    hr = right // 3 + 1
    return g <= hr <= g + h


def blockfree(w):
    if os.environ.get("SEAM_BLOCKS"): return True
    for i in range(len(w) - 2):
        a, b, c = w[i], w[i + 1], w[i + 2]
        if a % 3 == 0 and b % 3 == 0 and a // 3 == b // 3 == c // 3:
            return False
    return True


def good_place(win):
    """win = letters q-1, q, q+1, ..., (ring order); is the place q good?"""
    ga = win[0] % 3
    ha = win[0] // 3 + 1
    hq, gq = win[1] // 3 + 1, win[1] % 3
    rest = [(l // 3 + 1, l % 3) for l in win[2:]]
    for off in range(0, TT):
        reg = seam_lib2.closing_region(ga, hq, gq, rest, off, maxK=MAXK, ha=ha)
        if reg is None:
            continue
        K = reg["K"]
        if 2 + K + GUARD > len(win):
            continue
        key = (ga, hq, gq, "".join(str(l) for l in win[2:2 + K + GUARD]), off, 1 if reg["wide"] else 0)
        if key in univ:
            return True
    return False


WIN = MAXK + 2 + GUARD
# all tight block-free words of WIN letters (ring order, left to right)
words = [[l] for l in letters]
for step in range(WIN - 1):
    nxt = []
    for w in words:
        for l in letters:
            if tight_pair(w[-1], l) and blockfree(w[-2:] + [l] if len(w) >= 2 else w + [l]):
                nxt.append(w + [l])
    words = nxt
bad = [tuple(w) for w in words if (ALLOWED is None or tuple(w) in ALLOWED) and not good_place(w)]
print("tight words of %d letters: %d, bad at their second letter: %d" % (WIN, len(words), len(bad)))
badset = set(bad)
succ = {}
for w in bad:
    for l in letters:
        w2 = w[1:] + (l,)
        if w2 in badset and tight_pair(w[-1], l) and blockfree(list(w[-2:]) + [l]):
            succ.setdefault(w, []).append(w2)
alive = set(badset)
changed = True
while changed:
    changed = False
    for w in list(alive):
        if not any(s in alive for s in succ.get(w, [])):
            alive.discard(w)
            changed = True
# also need a predecessor in alive
changed = True
while changed:
    changed = False
    pred = set()
    for w in alive:
        for s in succ.get(w, []):
            if s in alive:
                pred.add(s)
    for w in list(alive):
        if w not in pred:
            alive.discard(w)
            changed = True
    for w in list(alive):
        if not any(s in alive for s in succ.get(w, [])):
            alive.discard(w)
            changed = True
print("bad words on a closed walk: %d" % len(alive))
if OUTFILE:
    with open(OUTFILE, "w", encoding="utf-8") as fo:
        for w in sorted(alive):
            fo.write("".join(str(x) for x in w) + chr(10))
if alive:
    # show a few cycles
    shown = 0
    for w in sorted(alive):
        if shown >= 12:
            break
        shown += 1
        print("   ", " ".join("%d;%d" % (l // 3 + 1, l % 3) for l in w))

# largest and smallest mean number of left-movers per row on a closed walk of bad words (Karp)
if alive:
    verts = sorted(alive)
    idx = {w: i for i, w in enumerate(verts)}
    edges = []
    for w in verts:
        for s in succ.get(w, []):
            if s in alive:
                edges.append((idx[w], idx[s], w[1] % 3))      # weight: left-movers of the row at the place of the window
    nV = len(verts)

    def cycle_mean(sign):
        NEG = float("-inf")
        best_overall = NEG
        # Karp on every strongly connected part: start from every vertex is too slow, so use a virtual source
        D = [[NEG] * nV for _ in range(nV + 1)]
        for v in range(nV):
            D[0][v] = 0.0
        for k in range(1, nV + 1):
            Dk = D[k]
            Dp = D[k - 1]
            for (u, v, wgt) in edges:
                if Dp[u] > NEG:
                    val = Dp[u] + sign * wgt
                    if val > Dk[v]:
                        Dk[v] = val
        for v in range(nV):
            if D[nV][v] == NEG:
                continue
            m = min((D[nV][v] - D[k][v]) / (nV - k) for k in range(nV) if D[k][v] > NEG)
            if m > best_overall:
                best_overall = m
        return best_overall

    raise SystemExit(0)
    lo = -cycle_mean(-1)
    print("closed walks of bad words: mean number of left-movers per row between %.4f and %.4f" % (lo, hi))
