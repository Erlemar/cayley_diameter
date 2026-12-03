"""Two-stage local chunks for the start phase on tight rings, and a cyclic parser.

Local model as in chunks.py (right jumps only, potential rule, a wall on the right).  A chunk is a window of m
consecutive right-movers.  Its moves are split in two stages:
   stage 1 : moves that are valid with the original wall (the next right-mover, g_m left-movers away);
   stage 2 : moves that are valid after the right neighbour has finished its stage 1, i.e. with
             x extra left-movers in front of the wall (x = the neighbour's lead after stage 1).
All chunks do stage 1 (in any order), then all chunks do stage 2.  A valid sequence stays valid when more
left-movers appear in front of the wall, so the order does not matter.

Outcome of a chunk for a given x:  (lead1, lead2, trail2, inner2)
   lead1  left-movers in front of its first right-mover after stage 1 (offered to the left neighbour),
   lead2, trail2  the same and the number of left-movers directly in front of the wall, at the end,
   inner2 True if three consecutive left-movers stand strictly inside the chunk at the end.
A deferred pair (two right-movers with h = 1, left untouched, Lemma 18) is a chunk without moves.

The ring is accepted if the chunks close up cyclically, all needs are 0 (or deferred), and at the end three
consecutive left-movers exist: inside a chunk or at a junction (trail2 of a chunk plus lead2 of its right
neighbour).
"""
import sys
from functools import lru_cache

WALL = 99
XCAP = 4


def _moves(a, nd):
    """all legal jumps from the local state (a, nd)"""
    L = len(a)
    out = []
    for pos, tk in enumerate(a):
        if tk == 0 or tk == WALL:
            continue
        if pos + 3 >= L:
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
        out.append((tuple(b), nd2))
    return out


def _closure(start):
    seen = {start}
    stack = [start]
    while stack:
        st = stack.pop()
        for nx in _moves(*st):
            if nx not in seen:
                seen.add(nx)
                stack.append(nx)
    return seen


def _lead(a):
    return next(i for i, tk in enumerate(a) if tk != 0)


@lru_cache(maxsize=None)
def stage1_states(letters):
    m = len(letters)
    arr = []
    for i, (h, g) in enumerate(letters):
        arr.append(i + 1)
        arr.extend([0] * g)
    arr.append(WALL)
    needs = tuple(2 if h == 1 else 1 for h, g in letters)
    return frozenset(_closure((tuple(arr), needs)))


@lru_cache(maxsize=None)
def outcomes(letters, x):
    """set of (lead1, lead2, trail2, inner2) for extra room x in stage 2"""
    res = set()
    for a, nd in stage1_states(letters):
        lead1 = _lead(a)
        w = a.index(WALL)
        a2 = a[:w] + (0,) * x + (WALL,)
        for b, nd2 in _closure((a2, nd)):
            if any(nd2):
                continue
            first = _lead(b)
            wb = b.index(WALL)
            trail = 0
            k = wb - 1
            while k >= 0 and b[k] == 0:
                trail += 1
                k -= 1
            inner = False
            run = 0
            for tk in b[first:wb - trail]:
                if tk == 0:
                    run += 1
                    if run >= 3:
                        inner = True
                else:
                    run = 0
            res.add((lead1, min(first, XCAP), min(trail, XCAP), inner))
    return frozenset(res)


def chunk_options(h, g, idx, x):
    """idx: indices of the right-movers of the chunk (left to right).  Yields (lead1, lead2, trail2, inner2)."""
    letters = tuple((h[i], g[i]) for i in idx)
    opts = set(outcomes(letters, min(x, XCAP)))
    if len(idx) == 2 and h[idx[0]] == 1 and h[idx[1]] == 1:
        opts.add((0, 0, min(g[idx[1]] + x, XCAP), False))     # deferred pair: nothing moves
    return opts


def parse_ring(h, g, maxm=4):
    a = len(h)
    for cut in range(a):                     # the first chunk placed ends at particle `cut`
        for x0 in range(0, XCAP + 1):        # guessed lead1 of the chunk to the right of the first one
            # state: (done, lead1 of the last placed chunk, lead2 of the last placed chunk, packet flag,
            #         trail2 of the first chunk)
            stack = [(0, None, None, False, None)]
            seen = set()
            while stack:
                done, l1, l2, flag, tfirst = stack.pop()
                if done == a:
                    # closure: the first chunk's right neighbour is the last placed chunk
                    if min(l1, XCAP) == x0 and (flag or tfirst + l2 >= 3):
                        return True
                    continue
                key = (done, l1, l2, flag, tfirst)
                if key in seen:
                    continue
                seen.add(key)
                last = (cut - done) % a
                x = x0 if done == 0 else l1
                for m in range(1, maxm + 1):
                    if done + m > a:
                        break
                    idx = [(last - m + 1 + k) % a for k in range(m)]
                    for lead1, lead2, trail2, inner in chunk_options(h, g, idx, x):
                        nflag = flag or inner
                        if done > 0 and trail2 + l2 >= 3:
                            nflag = True
                        stack.append((done + m, lead1, lead2, nflag, trail2 if done == 0 else tfirst))
    return False


def main():
    a = int(sys.argv[1])
    path = sys.argv[2]
    maxm = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    maxr = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 9
    sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
    import gap_game as gg
    total = 0
    bad = 0
    for line in open(path, encoding="utf-8"):
        v = [int(t) for t in line.split()]
        if len(v) != 2 * a:
            continue
        h, g = v[0::2], v[1::2]
        if sum(h) % 2:
            continue
        b = sum(g)
        n = a + b
        if b % 3:
            continue
        gg.N, gg.A, gg.B = n, a, b
        word = "L" * g[a - 1]
        for i in range(a):
            word += "R"
            if i < a - 1:
                word += "L" * g[i]
        res = gg.build(word, h)
        if res is None or gg.lmin(res[0]) != a * b - sum(h):
            continue
        total += 1
        if not parse_ring(h, g, maxm):
            bad += 1
            if bad <= 10:
                print("   not parsed: h=%s g=%s" % (h, g))
        if total >= maxr:
            break
    print("a=%d maxm=%d: %d valid rings with even e, not parsed: %d" % (a, maxm, total, bad))


if __name__ == "__main__":
    main()
