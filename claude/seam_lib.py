"""Lines of the retyped lap route for rings with one left-mover in every gap (letters (1;1) and (2;1)), b = 1 mod 3.

Names: the ring has right-movers R_i with needs h_i and one left-mover l_i after each.  rho* = R_q, lambda* = l_(q+off)
(off = 1 or 2).  The block is l_(q-1), rho*, l_q.  The line reads leftwards R_(q-1), R_(q-2), ..., R_(q+5) (ordinary
letters) and then the closing part R_(q+4), ..., R_(q+1) with lambda*.

build_line(hs_close, off, hrho, rows): explicit line.
   hs_close = (h_(q+1), h_(q+2), h_(q+3), h_(q+4)); rows = list of (h, progress) for R_(q+5), R_(q+6), ... (left to
   right), progress None = fresh (0); after the last row three more left-movers stand (enough for a complete row).
   Returns (rk, nright): rk[i] = target index of the token at index i of the CURRENT arrangement.
"""


def build_line(hs_close, off, hrho, rows):
    toks = []      # initial order: (kind, h or None); kind 'R', 'lam', 'L'
    h1, h2, h3, h4 = hs_close
    if off == 1:
        toks += [("R", h1), ("lam", None), ("R", h2), ("L", None), ("R", h3), ("L", None), ("R", h4), ("L", None)]
        hl = 1 + (1 if h3 == 2 else 0)      # R_(q+2) skips l_(q+1) always, R_(q+3) when its need is 2
    else:
        toks += [("R", h1), ("L", None), ("R", h2), ("lam", None), ("R", h3), ("L", None), ("R", h4), ("L", None)]
        hl = 1 + (1 if h4 == 2 else 0)
    nclose = len(toks)
    for h, pr in rows:
        toks += [("R", h), ("L", None)]
    toks += [("L", None)] * 3
    N = len(toks)
    final = [None] * N; used = [False] * N
    for i, (k, h) in enumerate(toks):
        if k == "R":
            t = i + 4 - h
        elif k == "lam":
            t = i + 4 + hl
        else:
            continue
        if t >= N or used[t]:
            return None
        final[i] = t; used[t] = True
    lefts = [i for i, (k, h) in enumerate(toks) if k == "L"]
    k4 = 2      # the third left-typed token of the line stands in the 4th left-typed place after rho*
    lf = lefts[:k4 - hrho] + [lefts[k4]] + lefts[k4 - hrho:k4] + lefts[k4 + 1:]
    free = [t for t in range(N) if not used[t]]
    for t, i in zip(free, lf):
        final[i] = t
    # current arrangement: the rows with progress
    cur = list(range(nclose))      # indices of the tokens of the closing part, in order
    # tokens of the rows: left-movers in order, right-movers after the left-mover reached
    row_R = [nclose + 2 * j for j in range(len(rows))]; row_L = [nclose + 2 * j + 1 for j in range(len(rows))] + [nclose + 2 * len(rows) + x for x in range(3)]
    place = {}      # number of left-movers of the row part on the left of each right-mover
    for j, (h, pr) in enumerate(rows):
        place[j] = j + (pr or 0)
    order = []
    for cnt in range(len(row_L) + 1):
        for j in range(len(rows)):
            if place[j] == cnt:
                order.append(row_R[j])
        if cnt < len(row_L):
            order.append(row_L[cnt])
    cur += order
    rk = [final[i] for i in cur]
    return rk, sum(1 for k, h in toks if k != "L")
