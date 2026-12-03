"""The exact-code lap at ring level WITH A LOAN (leftover), and replay on real tokens.

Model of lapc3.py (exact codes, right and left jumps, store, dump, credit counter) plus:
  phase G   the first letters (at most KG).  The rightmost token of the list may be put aside whatever its code:
            it joins the leftover X (zeros and right-movers only, at most XL tokens).  No other drop and no dump
            in this phase.  CLOSE ends the phase.
  phase M   the lap as before.
  phase W   when all letters are read: the image of the leftover stands just left of the list.  Its right-movers
            hop over the dumped triples (real perfect jumps), then the list becomes  X + stored zeros + list  and
            only jumps follow.  Accept: every code divisible by 3 and a packet.
Every schedule found is replayed on real tokens and finished by the sweep.

usage: lapc4.py "h;g h;g ..." [KG=4] [XL=5]        one ring, all origins
"""
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc
import lapreal as lr

sys.setrecursionlimit(1000000)
KMOV = 3; LMAX = 9; OMAX = 60; OMIN = -60; MCAP = 1; SMAX = 1; CMAX = 5; CINIT = 3
PATL = False        # left jumps only over (right-mover, x, right-mover)
KG = 4; XL = 5; LW = 22
BIG = 1000


def val(t):
    return BIG - t[1] if isinstance(t, tuple) else t


def unval(v):
    if v >= 500:
        off = BIG - v
        if off < OMIN or off > OMAX:
            return None
        return ("B", off)
    if v < 0 or v > SMAX:
        return None
    return v


def div3(t, bmod):
    if isinstance(t, tuple):
        return (bmod - t[1]) % 3 == 0
    return t % 3 == 0


def jumps(lst, cr):
    """all jumps of the list: (label, new list, credit used)"""
    out = []
    L = len(lst)
    for p in range(L - 3):
        tk = lst[p:p + 4]
        if isinstance(tk[0], tuple):
            u = val(tk[0]); w = [val(tk[1]), val(tk[2]), val(tk[3])]; d = 0; asc = -1
            for i in range(3):
                if u > w[i]:
                    u -= 1; d -= 1
                else:
                    w[i] += 1; d += 1; asc = i
            ok = d == -3 or (d == -1 and isinstance(tk[1 + asc], tuple) and cr >= 2)
            if ok:
                new = [unval(w[0]), unval(w[1]), unval(w[2]), unval(u)]
                if None not in new:
                    out.append((("RJUMP", p), lst[:p] + tuple(new) + lst[p + 4:], 2 if d == -1 else 0))
        if tk[3] == 0 and (not PATL or (isinstance(tk[0], tuple) and isinstance(tk[2], tuple))):
            v = 0; w = [val(tk[2]), val(tk[1]), val(tk[0])]; d = 0
            for i in range(3):
                if w[i] > v:
                    w[i] -= 1; d -= 1
                else:
                    v += 1; d += 1
            if PATL:
                ok = (d == -3 and tk[1] != 0) or (d == -1 and tk[1] == 0 and cr >= 2)
            else:
                ok = d == -3 or (d == -1 and cr >= 2 and sum(1 for i, x in enumerate((tk[2], tk[1], tk[0])) if isinstance(x, tuple) and val(x) - 1 == w[i]) == 2)
            if ok:
                new = [unval(v), unval(w[2]), unval(w[1]), unval(w[0])]
                if None not in new:
                    out.append((("LJUMP", p), lst[:p] + tuple(new) + lst[p + 4:], 2 if d == -1 else 0))
    return out


def has3(lst):
    run = 0
    for t in lst:
        if t == 0:
            run += 1
            if run >= 3:
                return True
        else:
            run = 0
    return False


def search(letters, bmod):
    N = len(letters)
    seen = set(); ops = []

    def rec(phase, nread, lst, m, pk, tz, cr, X):
        key = (phase, nread, lst, m, pk, tz, cr, X)
        if key in seen:
            return False
        seen.add(key)
        L = len(lst)
        if phase == "W":
            if all(div3(t, bmod) for t in lst) and (pk or has3(lst)):
                return True
            for lab, new, used in jumps(lst, cr):
                ops.append(lab)
                if rec("W", nread, new, 0, pk, tz, cr - used, X):
                    return True
                ops.pop()
            return False
        if phase == "M" and nread == N:
            if not X:
                if all(div3(t, bmod) for t in lst) and (pk or m >= 1 or has3(lst)):
                    return True
            else:
                new = X + (0,) * (3 * m) + lst
                if len(new) <= LW:
                    ops.append(("WRAP", len(X)))
                    if rec("W", nread, new, 0, pk or m >= 1, tz, cr, X):
                        return True
                    ops.pop()
        if phase == "G":
            ops.append(("CLOSE",))
            if rec("M", nread, lst, m, pk, 0 if X else tz, cr, X):
                return True
            ops.pop()
            if L and len(X) < XL and (lst[-1] == 0 or isinstance(lst[-1], tuple)):
                ops.append(("XDROP",))
                if rec("G", nread, lst[:-1], m, pk, tz, cr, (lst[-1],) + X):
                    return True
                ops.pop()
        elif L and div3(lst[-1], bmod):
            ntz = tz + 1 if lst[-1] == 0 else 0
            npk = pk
            if ntz >= 3:
                npk = True; ntz = 0
            if npk:
                ntz = 0
            ops.append(("DROP",))
            if rec(phase, nread, lst[:-1], m, npk, ntz, cr, X):
                return True
            ops.pop()
        for lab, new, used in jumps(lst, cr):
            ops.append(lab)
            if rec(phase, nread, new, m, pk, tz, cr - used, X):
                return True
            ops.pop()
        # dump (not in phase G) and store
        for i in range(L - 2):
            if lst[i] == 0 and lst[i + 1] == 0 and lst[i + 2] == 0:
                if all(isinstance(t, tuple) for t in lst[:i]):
                    if phase == "M" and all((not isinstance(t, tuple)) or t[1] - 3 >= OMIN for t in lst[i + 3:]):
                        ops.append(("DUMP", i))
                        if rec(phase, nread, lst[:i] + tuple((("B", t[1] - 3) if isinstance(t, tuple) else t) for t in lst[i + 3:]), m, True, 0, cr, X):
                            return True
                        ops.pop()
                    if m < MCAP and all(t[1] + 3 <= OMAX for t in lst[:i]):
                        ops.append(("STORE", i))
                        if rec(phase, nread, tuple(("B", t[1] + 3) for t in lst[:i]) + lst[i + 3:], m + 1, pk, tz, cr, X):
                            return True
                        ops.pop()
                break
            if not isinstance(lst[i], tuple) and lst[i] != 0:
                break
        if nread < N and (phase == "M" or nread < KG):
            h, g = letters[nread]
            if sum(1 for t in lst if isinstance(t, tuple)) < KMOV:
                for j in range(m + 1):
                    off = h + 3 * (m - j)
                    if off > OMAX or 1 + g + 3 * j + L > LMAX:
                        continue
                    ops.append(("ADDL", j, g))
                    if rec(phase, nread + 1, (("B", off),) + (0,) * (g + 3 * j) + lst, m - j, pk, tz, min(CMAX, cr + h), X):
                        return True
                    ops.pop()
        return False

    if rec("G", 0, (), 0, False, 0, CINIT, ()):
        return list(ops)
    return None


def replay(t, o, ops):
    R = lapc.Lift(t)
    m = 0; nd = 0; front = o + 1; xlen = 0; wbase = None
    for op in ops:
        if op[0] == "ADDL":
            j, g = op[1], op[2]
            for _ in range(g):
                if R.code(front - 1) != 0:
                    raise AssertionError("a gap token is not a zero")
                front -= 1
            pos = front - 1
            for _ in range(nd + m - j):
                R.jump_right(pos); pos += 3
            front -= 1; m -= j
        elif op[0] == "RJUMP":
            R.jump_right((wbase if wbase is not None else front + 3 * (nd + m)) + op[1])
        elif op[0] == "LJUMP":
            R.jump_left((wbase if wbase is not None else front + 3 * (nd + m)) + op[1])
        elif op[0] in ("STORE", "DUMP"):
            for q in range(op[1] - 1, -1, -1):
                R.jump_right(front + 3 * (nd + m) + q)
            if op[0] == "STORE":
                m += 1
            else:
                nd += 1
        elif op[0] == "XDROP":
            xlen += 1
        elif op[0] == "WRAP":
            # the image of the leftover is at front - xlen .. front - 1; its right-movers hop over the dumped triples
            for k in range(nd):
                for q in range(front - 1 + 3 * k, front - 1 - xlen + 3 * k, -1):
                    if R.code(q) != 0:
                        R.jump_right(q)
            wbase = front + 3 * nd - xlen
    R.sweep()
    return R


def origins(hs, gz):
    a = len(hs); b = sum(gz); bmod = b % 3
    hh = [hs[a - 1 - r] for r in range(a)]; gg = [gz[a - 1 - r] for r in range(a)]
    R = lr.Real(hh, gg)
    good = []
    for k0 in range(a):
        letters = [(hs[(k0 + i) % a], gz[(k0 + i) % a]) for i in range(a)]
        ops = search(letters, bmod)
        if ops is None:
            continue
        r0 = (a - 1 - k0) % a
        cut = R.carpos[r0] + gg[r0]
        Lf = replay(list(R.t), cut, ops)
        e = sum(hs)
        if 3 * Lf.moves != a * b - e + 2 * Lf.minus1 or 2 * Lf.minus1 > e + CINIT:
            raise AssertionError("count")
        good.append(k0)
    return good


if __name__ == "__main__":
    toks = sys.argv[1].split()
    if len(sys.argv) > 2:
        KG = int(sys.argv[2])
    if len(sys.argv) > 3:
        XL = int(sys.argv[3])
    hs = [int(t.split(";")[0]) for t in toks]; gz = [int(t.split(";")[1]) for t in toks]
    for patl in (True, False):
        PATL = patl
        good = origins(hs, gz)
        print("a=%d b=%d, left jumps %s, loan of at most %d tokens in the first %d letters: origins with a replayed lap %d of %d" % (len(hs), sum(gz), "pattern" if patl else "any three", XL, KG, len(good), len(hs)))
