"""Local finishing moves ("chunks") for the start phase on tight rings, and a parser.

Local model (right jumps only, potential rule).  A window of m consecutive right-movers P1..Pm with holes
h_i in {1, 2} and gaps g_i (left-movers after P_i); after the last one there are g_m + x left-movers and then a
WALL (a right-mover that is larger than everything in the window and takes no part).  need(P_i) = 2 if h_i = 1,
1 if h_i = 2 (code modulo 3 when 3 | b).

A token M may jump over its next three tokens if none of them is the wall or beyond it and
   all three are smaller (left-movers, or right-movers with a smaller index)              -> perfect, needs unchanged
   exactly one is larger, it is a right-mover Q, and need(M) != 0 != need(Q)             -> type (a), both needs + 1
The chunk is FINISHED when all needs are 0.  Outcome of a finished chunk:
   lead  = number of left-movers before the first right-mover (they may be used by the right-movers further left),
   trail = number of left-movers directly before the wall,
   inner = True if three consecutive left-movers stand somewhere after the first right-mover.

finish(letters, x) returns the set of outcomes (lead, trail, inner).
"""
import sys
from functools import lru_cache

WALL = 99


@lru_cache(maxsize=None)
def finish(letters, x):
    """letters: tuple of (h, g) for P1..Pm; x: extra left-movers before the wall"""
    m = len(letters)
    arr = []
    for i, (h, g) in enumerate(letters):
        arr.append(i + 1)
        arr.extend([0] * (g + (x if i == m - 1 else 0)))
    arr.append(WALL)
    needs = tuple(2 if h == 1 else 1 for h, g in letters)
    start = (tuple(arr), needs)
    seen = {start}
    stack = [start]
    outs = set()
    while stack:
        a, nd = stack.pop()
        if not any(nd):
            first = next(i for i, tk in enumerate(a) if tk != 0)
            lead = first
            w = a.index(WALL)
            trail = 0
            k = w - 1
            while k >= 0 and a[k] == 0:
                trail += 1
                k -= 1
            inner = False
            run = 0
            for tk in a[first:w]:
                if tk == 0:
                    run += 1
                    if run >= 3:
                        inner = True
                else:
                    run = 0
            outs.add((lead, trail, inner))
            # a finished chunk may still make perfect jumps; they are explored below as well
        L = len(a)
        for pos, tk in enumerate(a):
            if tk == 0 or tk == WALL:
                continue
            if pos + 3 >= L:            # the third token would be the wall or beyond
                continue
            nxt = a[pos + 1:pos + 4]
            if WALL in nxt:
                continue
            larger = [q for q in nxt if q != 0 and q > tk]
            if len(larger) == 0:
                nd2 = nd
            elif len(larger) == 1:
                q = larger[0]
                if nd[tk - 1] == 0 or nd[q - 1] == 0:
                    continue
                lst = list(nd)
                lst[tk - 1] = (lst[tk - 1] + 1) % 3
                lst[q - 1] = (lst[q - 1] + 1) % 3
                nd2 = tuple(lst)
            else:
                continue
            b = list(a)
            b[pos], b[pos + 1], b[pos + 2], b[pos + 3] = nxt[0], nxt[1], nxt[2], tk
            st = (tuple(b), nd2)
            if st not in seen:
                seen.add(st)
                stack.append(st)
    return frozenset(outs)


def tight_ok(h1, g1, h2):
    return g1 <= h2 <= g1 + h1


def parse_ring(h, g, maxm=4, xcap=6):
    """Is there a decomposition of the cyclic ring into chunks (finishing chunks and deferred pairs of
    right-movers with h = 1) that ends with a packet?  Returns a description or None."""
    a = len(h)
    for seed_end in range(a):                      # the seed chunk ends at particle seed_end
        # consume particles seed_end, seed_end - 1, ... (cyclically); state: (number consumed, x, flag, t_seed)
        # depth-first search
        stack = [(0, 0, False, None, [])]
        seen = set()
        while stack:
            done, x, flag, tseed, plan = stack.pop()
            if done == a:
                if flag or (tseed is not None and x + tseed >= 3):
                    return seed_end, plan
                continue
            key = (done, x, flag, tseed)
            if key in seen:
                continue
            seen.add(key)
            last = (seed_end - done) % a
            # deferred pair (not as the seed: the seed has to be a finishing chunk only if tseed matters;
            # a deferred pair as first chunk is allowed too, with trailing = g[last])
            if done + 2 <= a:
                i1 = (last - 1) % a
                if h[i1] == 1 and h[last] == 1:
                    nflag = flag or (g[last] + x >= 3 and done > 0)
                    nts = tseed if done > 0 else g[last]
                    stack.append((done + 2, 0, nflag, nts, plan + [("defer", i1, last)]))
            for m in range(1, maxm + 1):
                if done + m > a:
                    break
                idx = [(last - m + 1 + k) % a for k in range(m)]
                letters = tuple((h[i], g[i]) for i in idx)
                for lead, trail, inner in finish(letters, min(x, xcap)):
                    nts = tseed if done > 0 else trail
                    nflag = flag or inner or (done > 0 and trail >= 3)
                    stack.append((done + m, lead, nflag, nts, plan + [("finish", tuple(idx), lead)]))
    return None


def main():
    a = int(sys.argv[1])
    path = sys.argv[2]
    maxm = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    total = 0
    bad = 0
    for line in open(path, encoding="utf-8"):
        v = [int(t) for t in line.split()]
        if len(v) != 2 * a:
            continue
        h, g = v[0::2], v[1::2]
        if sum(h) % 2:
            continue
        total += 1
        res = parse_ring(h, g, maxm)
        if res is None:
            bad += 1
            if bad <= 10:
                print("   not parsed: h=%s g=%s" % (h, g))
    print("a=%d maxm=%d: %d rings with even e, not parsed: %d" % (a, maxm, total, bad))


if __name__ == "__main__":
    main()
