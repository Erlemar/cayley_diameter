"""Local chunks with an exposed needy right-mover at the interface, and a cyclic parser (start phase, tight rings).

Right jumps only, potential rule.  The ring is cut into windows of consecutive right-movers, processed from
right to left.  When a window is processed, everything to its right is finished except possibly ONE right-mover
E, the first one on the right, which may still be needy ("exposed").  Local model of a window P1..Pm:

    P1 [g1] P2 [g2] ... Pm [gm + x left-movers]  E(need nuE) [t left-movers]  WALL

need(P_i) = 2 if h_i = 1, 1 if h_i = 2.  E is larger than every P_i and never moves here; the wall is larger
and can never be in a window of a jump.  A jump of M over its next three tokens is allowed if all three are
smaller (perfect) or exactly one is larger, that one is a right-mover Q (possibly E), and M and Q are both
needy (type (a), both needs + 1).

The window is finished when every right-mover has need 0 except possibly the first right-mover of the final
arrangement.  Outcome: (lead, nu, t, inner, trail)
   lead  left-movers before the first right-mover,   nu  its need,   t  left-movers directly after it,
   inner True if three consecutive left-movers stand where nobody will touch them any more
         (after the first right-mover if nu = 0, after the second one otherwise),
   trail left-movers directly before the wall (used only for the first window, whose right side is a plain wall).
A deferred pair (two right-movers with h = 1, untouched; Lemma 18) is a window without moves, with nu = 0.

usage: chunks3.py a ringfile [maxm] [maxrings]
"""
import sys
from functools import lru_cache

WALL = 99
EXP = 50
CAP = 4


def _moves(a, nd, ne):
    L = len(a)
    out = []
    for pos, tk in enumerate(a):
        if tk == 0 or tk == WALL or tk == EXP:
            continue
        if pos + 3 >= L:
            continue
        nxt = a[pos + 1:pos + 4]
        if WALL in nxt:
            continue
        larger = [q for q in nxt if q != 0 and q > tk]
        if len(larger) == 0:
            nd2, ne2 = nd, ne
        elif len(larger) == 1:
            q = larger[0]
            if nd[tk - 1] == 0:
                continue
            if q == EXP:
                if ne == 0:
                    continue
                lst = list(nd)
                lst[tk - 1] = (lst[tk - 1] + 1) % 3
                nd2, ne2 = tuple(lst), (ne + 1) % 3
            else:
                if nd[q - 1] == 0:
                    continue
                lst = list(nd)
                lst[tk - 1] = (lst[tk - 1] + 1) % 3
                lst[q - 1] = (lst[q - 1] + 1) % 3
                nd2, ne2 = tuple(lst), ne
        else:
            continue
        b = list(a)
        b[pos], b[pos + 1], b[pos + 2], b[pos + 3] = nxt[0], nxt[1], nxt[2], tk
        out.append((tuple(b), nd2, ne2))
    return out


@lru_cache(maxsize=None)
def outcomes(letters, x, nuE, t):
    """letters: ((h, g), ...) for P1..Pm.  nuE = -1 means: no exposed right-mover, a plain wall after x left-movers"""
    m = len(letters)
    arr = []
    for i, (h, g) in enumerate(letters):
        arr.append(i + 1)
        arr.extend([0] * g)
    arr.extend([0] * x)
    if nuE >= 0:
        arr.append(EXP)
        arr.extend([0] * t)
    arr.append(WALL)
    needs = tuple(2 if h == 1 else 1 for h, g in letters)
    start = (tuple(arr), needs, max(nuE, 0))
    seen = {start}
    stack = [start]
    res = set()
    while stack:
        a, nd, ne = stack.pop()
        # finished?
        parts = [tk for tk in a if tk != 0 and tk != WALL]
        first = parts[0]
        ok = True
        for tk in parts[1:]:
            need = ne if tk == EXP else nd[tk - 1]
            if need != 0:
                ok = False
                break
        if ok:
            nu = ne if first == EXP else nd[first - 1]
            i0 = a.index(first)
            lead = i0
            tt = 0
            k = i0 + 1
            while a[k] == 0:
                tt += 1
                k += 1
            w = a.index(WALL)
            trail = 0
            k2 = w - 1
            while k2 >= 0 and a[k2] == 0:
                trail += 1
                k2 -= 1
            # persistent runs
            begin = i0 + 1
            if nu != 0:
                # after the second right-mover
                k3 = i0 + 1
                while k3 < w and a[k3] == 0:
                    k3 += 1
                begin = k3 + 1
            inner = False
            run = 0
            for tk in a[begin:w]:
                if tk == 0:
                    run += 1
                    if run >= 3:
                        inner = True
                else:
                    run = 0
            res.add((min(lead, CAP), nu, min(tt, CAP), inner, min(trail, CAP)))
        for st in _moves(a, nd, ne):
            if st not in seen:
                seen.add(st)
                stack.append(st)
    return frozenset(res)


def parse_ring(h, g, maxm=3):
    a = len(h)
    for cut in range(a):
        # state: (done, lead, nu, t, flag, trail of the first window)
        stack = [(0, 0, -1, 0, False, None)]
        seen = set()
        while stack:
            done, lead, nu, t, flag, tfirst = stack.pop()
            if done == a:
                if nu == 0 and (flag or lead + tfirst >= 3):
                    return True
                continue
            key = (done, lead, nu, t, flag, tfirst)
            if key in seen:
                continue
            seen.add(key)
            last = (cut - done) % a
            # deferred pair
            if done + 2 <= a and nu <= 0:
                i1 = (last - 1) % a
                if h[i1] == 1 and h[last] == 1:
                    run = g[last] + lead
                    nflag = flag or (done > 0 and run >= 3)
                    stack.append((done + 2, 0, 0, g[i1], nflag, g[last] if done == 0 else tfirst))
            for m in range(1, maxm + 1):
                if done + m > a:
                    break
                idx = [(last - m + 1 + k) % a for k in range(m)]
                letters = tuple((h[i], g[i]) for i in idx)
                for lead2, nu2, t2, inner, trail in outcomes(letters, lead, nu, t):
                    stack.append((done + m, lead2, nu2, t2, flag or inner, trail if done == 0 else tfirst))
    return False


def main():
    a = int(sys.argv[1])
    path = sys.argv[2]
    maxm = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    maxr = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 9
    sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
    import gap_game as gg
    total = 0
    bad = 0
    for line in open(path, encoding="utf-8"):
        v = [int(tk) for tk in line.split()]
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
