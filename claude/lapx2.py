"""One lap with a leftover and with deferred pairs, checked on real tokens.

As lapx.py, plus: a right-mover that entered with need 1 and was never in a jump of type (a) is marked; when the
two rightmost right-movers of the list are marked and in natural order they may leave the list together
(DROP2).  They form a deferred pair of Lemma 18 and are sorted by the final sweep (gsl_check.sweep_with_pairs).

usage: lapx2.py ringfile [maxrings] [D=3] [JMAX=3]      lines of "h;g" tokens, reading order
       lapx2.py -w "h;g h;g ..." [D] [JMAX]             one ring given on the command line
Every schedule found is replayed on the real lift and must sort it in a*b/3 moves with sum(h)/2 jumps of type (a).
"""
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapreal as lr
import gsl_check as gs

sys.setrecursionlimit(1000000)
KWIN = 3
MCAP = 2
LMAX = 16
LEND = 24
R_KWRAP = False     # the leftover enters through the window, at most KWIN right-movers in the list after the wrap
R_NATURAL = False   # the leftover must be in natural order from its cut on
R_TWOPHASE = False  # gadget of the first KG right-movers: a needy drop only while at most KG are read, and once the
#                     leftover holds a needy right-mover no further one enters beyond KG until the list is clear
KG = 3
R_SELF = False      # gadget in episodes: after a needy drop the next right-mover enters only when the list holds no
#                     right-mover; needy drops only among the first KG right-movers; the leftover comes back only
#                     when the list holds no right-mover (it finishes with the free left-movers alone)
TWOPHASE = False      # True: the restrictions of lapxdfa2 (gadget of the first <= 3 right-movers, all dropped
#                       before the fourth enters; leftover in natural order; leftover enters one right-mover at
#                       a time through the window)


def search(h, g, o, D, jmax, origin_only=True):
    a = len(h)
    car = [(o - k) % a for k in range(a)]
    seen = set()
    ops = []

    def packet(lst, m, pk):
        if pk or m >= 1:
            return True
        run = 0
        for t in lst:
            if t == 0:
                run += 1
                if run >= 3:
                    return True
            else:
                run = 0
        return False

    def has3(tokens):
        run = 0
        for t in tokens:
            if t == 0:
                run += 1
                if run >= 3:
                    return True
            else:
                run = 0
        return False

    def rec(nread, lst, m, pk, X, nx, wrapped, gopen=True):
        key = (nread, lst, m, pk, X, nx, wrapped, gopen)
        if key in seen:
            return False
        seen.add(key)
        acts = [i for i, t in enumerate(lst) if t != 0]
        xneedy = any(t != 0 and t[1] for t in X)
        if nread == a and (wrapped or not xneedy) and all(lst[i][1] == 0 for i in acts) and (packet(lst, m, pk) or (not wrapped and has3(X))):
            return True
        # WRAP
        if nread == a and not wrapped and xneedy and not (R_SELF and acts):
            first = min(i for i, t in enumerate(X) if t != 0 and t[1])
            xn = tuple((t if t == 0 else (t[0] + a, t[1], t[2], 0)) for t in X[first:])
            new = xn + (0,) * (3 * m) + lst
            okw = len(new) <= LEND
            if R_NATURAL:
                ks = [t[0] for t in xn if t != 0]
                if any(ks[i] <= ks[i + 1] for i in range(len(ks) - 1)):
                    okw = False
            if R_KWRAP and sum(1 for t in new if t != 0) > KWIN:
                okw = False
            if okw:
                ops.append(("WRAP", tuple(0 if t == 0 else 1 for t in xn)))
                if rec(nread, new, 0, pk or has3(X[:first]), (), nx, True, gopen):
                    return True
                ops.pop()
        # DROP
        if acts:
            last = acts[-1]
            t = lst[last]
            tail = len(lst) - 1 - last
            if t[1] == 0 or (not wrapped and nx < D and (not R_TWOPHASE or (gopen and nread <= KG)) and (not R_SELF or (gopen and nread <= KG))):
                ops.append(("DROP",))
                if not wrapped and nx < D:
                    nX = lst[last:] + X
                    nnx = nx + 1
                else:
                    nX = X
                    nnx = nx
                if rec(nread, lst[:last], m, pk or (tail >= 3 and nX is X), nX, nnx, wrapped, gopen):
                    return True
                ops.pop()
            # DROP2: deferred pair
            if len(acts) >= 2:
                prev = acts[-2]
                tp = lst[prev]
                if t[3] == 1 and tp[3] == 1 and tp[0] > t[0]:
                    between = last - prev - 1
                    ops.append(("DROP2",))
                    if rec(nread, lst[:prev], m, pk or tail >= 3 or between >= 3, X, max(nx, D) if not wrapped else nx, wrapped, gopen):
                        return True
                    ops.pop()
        # JUMP
        for p in range(len(lst) - 3):
            x = lst[p]
            if x == 0 or x[2] >= jmax:
                continue
            w = [lst[p + 1], lst[p + 2], lst[p + 3]]
            larger = [i for i in range(3) if w[i] != 0 and w[i][0] < x[0]]
            if len(larger) >= 2:
                continue
            nxt = (x[0], x[1], x[2] + 1, x[3])
            if len(larger) == 1:
                u = w[larger[0]]
                if x[1] == 0 or u[1] == 0:
                    continue
                w[larger[0]] = (u[0], u[1] - 1, u[2], 0)
                nxt = (x[0], x[1] - 1, x[2] + 1, 0)
            new = lst[:p] + (w[0], w[1], w[2], nxt) + lst[p + 4:]
            ops.append(("JUMP", p))
            if rec(nread, new, m, pk, X, nx, wrapped, gopen):
                return True
            ops.pop()
        # STORE
        if m < MCAP:
            i = 0
            while i < len(lst):
                if lst[i] != 0:
                    i += 1
                    continue
                j = i
                while j < len(lst) and lst[j] == 0:
                    j += 1
                if j - i >= 3 and all(t == 0 or t[2] < jmax for t in lst[:i]):
                    new = tuple((t if t == 0 else (t[0], t[1], t[2] + 1, t[3])) for t in lst[:i]) + lst[i + 3:]
                    ops.append(("STORE", i))
                    if rec(nread, new, m + 1, pk, X, nx, wrapped, gopen):
                        return True
                    ops.pop()
                i = j
        # ADD
        if not wrapped and len(acts) < KWIN and nread < a and not (R_TWOPHASE and gopen and xneedy and acts and nread >= KG) and not (R_SELF and gopen and xneedy and acts):
            c = car[nread]
            for j in range(0, m + 1):
                if m - j > jmax:
                    continue
                new = ((nread, h[c], m - j, 1 if h[c] == 1 else 0),) + (0,) * (g[c] + 3 * j) + lst
                if len(new) > LMAX:
                    continue
                ops.append(("ADD", j))
                if rec(nread + 1, new, m - j, pk, X, nx, wrapped, gopen and nread + 1 <= KG):
                    return True
                ops.pop()
        return False

    if rec(0, (), 0, False, (), 0, False):
        return list(ops)
    return None


def replay(h, g, o, ops):
    R = lr.Real(h, g)
    a, n = R.a, R.n
    car = [(o - k) % a for k in range(a)]
    lst = []
    m = 0
    S = None
    nread = 0
    for op in ops:
        if op[0] == "ADD":
            j = op[1]
            c = car[nread]
            pc = R.carpos[c]
            if S is None:
                S = pc + g[c] + 1
            else:
                while pc + g[c] + 1 < S:
                    pc += n
                while pc + g[c] + 1 > S:
                    pc -= n
                if pc + g[c] + 1 != S:
                    raise AssertionError("block is not where it should be")
            pos = pc
            for _ in range(m - j):
                R.jump(pos, "perfect")
                pos += 3
            S = pc
            m -= j
            lst = [1] + [0] * (g[c] + 3 * j) + lst
            nread += 1
        elif op[0] == "JUMP":
            p = op[1]
            R.jump(S + 3 * m + p, "any")
            lst[p], lst[p + 1], lst[p + 2], lst[p + 3] = lst[p + 1], lst[p + 2], lst[p + 3], lst[p]
        elif op[0] == "STORE":
            i = op[1]
            for q in range(i - 1, -1, -1):
                if lst[q] != 0:
                    R.jump(S + 3 * m + q, "perfect")
                    lst[q], lst[q + 1], lst[q + 2], lst[q + 3] = lst[q + 1], lst[q + 2], lst[q + 3], lst[q]
            if lst[0] != 0 or lst[1] != 0 or lst[2] != 0:
                raise AssertionError("store: the triple did not reach the front")
            lst = lst[3:]
            m += 1
        elif op[0] == "DROP":
            last = max(i for i, t in enumerate(lst) if t != 0)
            lst = lst[:last]
        elif op[0] == "DROP2":
            acts = [i for i, t in enumerate(lst) if t != 0]
            lst = lst[:acts[-2]]
        elif op[0] == "WRAP":
            shape = list(op[1])
            S -= len(shape)
            lst = shape + [0] * (3 * m) + lst
            m = 0
            for i, s in enumerate(shape):
                if (not R.is_L(S + i)) != bool(s):
                    raise AssertionError("wrap: the leftover is not where it should be")
    # final sweep with deferred pairs (Lemma 18)
    L = gs.Lift(R.t)
    L.moves = R.moves
    L.typea = R.typea
    gs.sweep_with_pairs(L)
    if not L.is_sorted():
        raise AssertionError("not sorted")
    return L


def parse(line):
    hs = []
    gsz = []
    for tok in line.split():
        if ";" in tok:
            x, y = tok.split(";")
            if x.isdigit() and y.isdigit():
                hs.append(int(x))
                gsz.append(int(y))
    return hs, gsz


def solve_ring(hs, gsz, D, jmax, all_origins=False):
    """returns the list of reading indices (first letter of the lap) with a verified schedule"""
    a = len(hs)
    b = sum(gsz)
    hh = [hs[a - 1 - r] for r in range(a)]
    gg = [gsz[a - 1 - r] for r in range(a)]
    good = []
    for o in range(a):
        ops = search(hh, gg, o, D, jmax)
        if ops is None:
            continue
        L = replay(hh, gg, o, ops)
        if L.moves != a * b // 3 or 2 * L.typea != sum(hh):
            raise AssertionError("wrong count: %d moves, expected %d" % (L.moves, a * b // 3))
        good.append(a - 1 - o)
        if not all_origins:
            break
    return good


def main():
    if sys.argv[1] == "-w":
        hs, gsz = parse(sys.argv[2])
        D = int(sys.argv[3]) if len(sys.argv) > 3 else 3
        jmax = int(sys.argv[4]) if len(sys.argv) > 4 else 3
        good = solve_ring(hs, gsz, D, jmax, True)
        print("a=%d b=%d: origins with a verified schedule: %s" % (len(hs), sum(gsz), sorted(good)))
        return
    path = sys.argv[1]
    maxr = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    D = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    jmax = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    done = 0
    okc = 0
    bad = []
    for line in open(path, encoding="utf-8"):
        hs, gsz = parse(line)
        a = len(hs)
        if a < 3:
            continue
        b = sum(gsz)
        if b % 3 or sum(hs) % 2:
            continue
        done += 1
        if solve_ring(hs, gsz, D, jmax):
            okc += 1
        else:
            bad.append(line.strip())
        if done >= maxr:
            break
    print("rings %d: schedule (leftover D=%d, deferred pairs) found and replayed on real tokens: %d; none: %d" % (done, D, okc, len(bad)))
    for s in bad[:12]:
        print("   none:", s)


if __name__ == "__main__":
    main()
