"""seam_lib4: seam_lib3 with the WIDE variant for width 5: when the right-mover R_(q-1) before the block has need 1,
its row has 4 cells and the block only 3 tokens.  Then R_(q-1) jumps over the block once more (one extra move), stands
next to R_(q+1) and joins the closing part as a first row with one cell and no own left-mover; the line is cut
before it, and the last ordinary row is R_(q-2).  closing_region(..., ha=h_(q-1)) returns "wide": True in this case.
seam_lib3: seam_lib2 for both widths.  T = 4 for b = 1 mod 3 and T = 5 for b = 2 mod 3 (set seam_lib3.T before use).
Lines of the retyped lap route for tight rings with any letters (h; g): the closing part in general.

Ring order: right-movers R_i with letters (h_i, g_i), R_i is followed by its g_i left-movers.  rho* = R_q;
the left-movers after rho* are numbered 1, 2, 3, ... (through the following rows); lambda* is number off + 1.
The block is: the g_(q-1) left-movers after R_(q-1), rho*, and the first j = 2 - g_(q-1) left-movers after rho*.

closing_region(ga, hq, gq, letters, off): letters = [(h, g) of R_(q+1), R_(q+2), ...] (as many as known).
   Returns None if the seam is not admissible or more letters are needed, else a dict with
   K (rows R_(q+1..q+K) belong to the closing part), toks (list of (kind, h), kind "L", "lam" or "R"), hl, j,
   need_tag.
build_line(region, hq, rows): rows = [(h, g, progress or None)] for R_(q+K+1), ... (left to right).  Returns
   (rk, nright): rk[i] = target index of the token at place i of the current arrangement.
"""


T = 4
NEEDL_EXTRA = 0      # further left-movers that the closing part must contain (for experiments)


def closing_region(ga, hq, gq, letters, off, maxK=8, ha=None):
    j = 2 - ga
    if j < 0 or gq < j or off < j or T - hq <= j:
        return None
    wide = ha is not None and T - ha > 3
    if wide and (T - ha != 4 or off <= j):
        return None
    needL = max(T + 1, off + 3) + NEEDL_EXTRA
    cum = gq
    K = None
    for m, (h, g) in enumerate(letters, start=1):
        cum += g
        if cum >= needL:
            K = m
            break
    if K is None or K > maxK:
        return None
    toks = [("R", T - 1)] if wide else []      # wide: R_(q-1) with one cell left
    num = 0      # number of left-movers after rho* seen so far
    lam_seen = False
    for x in range(gq):
        num += 1
        if num <= j:
            continue      # in the block
        if num == off + 1:
            toks.append(("lam", None))
            lam_seen = True
        else:
            toks.append(("L", None))
    hl = 0
    since = 0      # left-movers after lambda*
    for m in range(1, K + 1):
        h, g = letters[m - 1]
        if lam_seen and since < h:
            hl += 1
        toks.append(("R", h))
        for x in range(g):
            num += 1
            if num == off + 1:
                toks.append(("lam", None))
                lam_seen = True
            else:
                toks.append(("L", None))
                if lam_seen:
                    since += 1
    if not lam_seen:
        return None
    return {"K": K, "toks": toks, "hl": hl, "j": j, "wide": wide, "need_tag": (T % 3 - gq - sum(g for h, g in letters[:K]) - (ga if wide else 0)) % 3}


def build_line(region, hq, rows):
    toks = list(region["toks"])
    hl = region["hl"]
    j = region["j"]
    nclose = len(toks)
    rowstart = []
    for (h, g, pr) in rows:
        rowstart.append(len(toks))
        toks.append(("R", h))
        toks += [("L", None)] * g
    if rows:
        h, g, pr = rows[-1]
        toks += [("L", None)] * max(0, T - h - g)
    toks.append(("L", None))      # one more token that stays where it is
    N = len(toks)
    final = [None] * N
    used = [False] * N
    for i, (k, h) in enumerate(toks):
        if k == "R":
            t = i + T - h
        elif k == "lam":
            t = i + T + hl
        else:
            continue
        if t >= N or used[t]:
            return None
        final[i] = t
        used[t] = True
    lefts = [i for i, (k, h) in enumerate(toks) if k == "L"]
    k4 = T - j - 1      # index, among the left-typed tokens of the line, of the T-th left-typed place after rho*
    if k4 - hq < 0 or k4 >= len(lefts):
        return None
    lf = lefts[:k4 - hq] + [lefts[k4]] + lefts[k4 - hq:k4] + lefts[k4 + 1:]
    free = [t for t in range(N) if not used[t]]
    for t, i in zip(free, lf):
        final[i] = t
    # current arrangement: closing part as it is, rows with progress
    cur = list(range(nclose))
    rowL = [i for i in range(nclose, N) if toks[i][0] == "L"]
    before = []      # number of row-part left-movers before each right-mover at the start
    cnt = 0
    for i in range(nclose, N):
        if toks[i][0] == "R":
            before.append(cnt)
        else:
            cnt += 1
    place = [before[x] + (rows[x][2] or 0) for x in range(len(rows))]
    order = []
    for c in range(len(rowL) + 1):
        for x in range(len(rows)):
            if place[x] == c:
                order.append(rowstart[x])
        if c < len(rowL):
            order.append(rowL[c])
    cur += order
    return [final[i] for i in cur], sum(1 for k, h in toks if k != "L")
