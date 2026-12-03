"""One lap with a loan and with LEFT JUMPS, searched on single rings and replayed on real tokens.

As lapx3.py, plus the move LJUMP: a left-mover that stands right behind three adjacent right-movers of the list
jumps left over them (a perfect left jump); each of the three needs grows by 1 modulo 3.  The number of jumps of
type (a) is limited by the budget: twice their number may not exceed the sum of the skips h_i.
Letters may have h = 0 (a right-mover that passes every left-mover) and any gap; the ring only has to be a
lift without same-type crossings (h_prev <= g + h in reading order).

(text of lapx3.py:) One lap with a loan, exactly the model of lapxdfa3.cpp.

Phases of a lap read from an origin (letters h;g in reading order):
  G  gadget: the first k0 <= KG right-movers.  ADD (window of three; after a needy drop only when the list holds no
     right-mover), JUMP, STORE, DROP of the rightmost right-mover with any need.  Every drop is recorded in X.
     The gadget is closed when the list holds no right-mover.
  M  main lap: ADD, JUMP, STORE, DROP (need 0), DROP2 (deferred pair).
  W  wrap, after the last letter, when the list holds no right-mover: the part of X from its leftmost needy
     right-mover on is followed in the ring by the 3m stored left-movers and the left-movers of the list; it must
     finish there (JUMP, DROP with need 0).
Accept: every need 0 and a packet (stored, three left-movers together, or left behind).

usage: lapx3.py ringfile [maxrings] [KG=5] [JMAX=3]
       lapx3.py -w "h;g h;g ..." [KG] [JMAX]          all origins of one ring
       lapx3.py -r a count seed [KG] [JMAX]           random balanced tight block-free rings with a right-movers
Every schedule found is replayed on the real lift and must sort it in a*b/3 moves with sum(h)/2 jumps of type (a).
"""
import random
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapreal as lr
import gsl_check as gs

sys.setrecursionlimit(1000000)
KWIN = 3
MCAP = 2
LMAX = 16
LEND = 40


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


LJ = True
DEFER = True      # deferred pairs (Lemma 18); sound for tight rings only


def search(h, g, o, KG, jmax):
    a = len(h)
    budget = sum(h) // 2
    bb = sum(g)
    need = [(x - bb) % 3 for x in h]      # code of a right-mover = b - h
    car = [(o - k) % a for k in range(a)]
    seen = set()
    ops = []

    def jumps(lst):
        for p in range(len(lst) - 3):
            x = lst[p]
            if x == 0 or x[2] >= jmax:
                continue
            w = [lst[p + 1], lst[p + 2], lst[p + 3]]
            larger = [i for i in range(3) if w[i] != 0 and w[i][0] < x[0]]
            if len(larger) >= 2:
                continue
            nxt = (x[0], x[1], x[2] + 1, x[3])
            ta = 0
            if len(larger) == 1:
                u = w[larger[0]]
                if x[1] == 0 or u[1] == 0:
                    continue
                w[larger[0]] = (u[0], u[1] - 1, u[2], 0)
                nxt = (x[0], x[1] - 1, x[2] + 1, 0)
                ta = 1
            yield (p, ta), lst[:p] + (w[0], w[1], w[2], nxt) + lst[p + 4:]

    def ljumps(lst):
        if not LJ:
            return
        for p in range(len(lst) - 3):
            x, y, z, l = lst[p], lst[p + 1], lst[p + 2], lst[p + 3]
            if x == 0 or y == 0 or z == 0 or l != 0:
                continue
            if x[2] >= jmax or y[2] >= jmax or z[2] >= jmax:
                continue
            yield p, lst[:p] + (0, (x[0], (x[1] + 1) % 3, x[2] + 1, x[3]), (y[0], (y[1] + 1) % 3, y[2] + 1, y[3]), (z[0], (z[1] + 1) % 3, z[2] + 1, z[3])) + lst[p + 4:]

    def stores(lst):
        i = 0
        while i < len(lst):
            if lst[i] != 0:
                i += 1
                continue
            j = i
            while j < len(lst) and lst[j] == 0:
                j += 1
            if j - i >= 3 and all(t == 0 or t[2] < jmax for t in lst[:i]):
                yield i, tuple((t if t == 0 else (t[0], t[1], t[2] + 1, t[3])) for t in lst[:i]) + lst[i + 3:]
            i = j

    def rec(phase, nread, lst, m, pk, X, na=0):
        if na > budget:
            return False
        key = (phase, nread, lst, m, pk, X, na)
        if key in seen:
            return False
        seen.add(key)
        acts = [i for i, t in enumerate(lst) if t != 0]
        xneedy = any(t != 0 and t[1] for t in X)
        if phase == "G":
            # close the gadget
            if not acts and nread >= 1:
                if xneedy:
                    first = min(i for i, t in enumerate(X) if t != 0 and t[1])
                    if len(lst) <= 5:
                        ops.append(("CLOSE",))
                        if rec("M", nread, lst, m, 1 if has3(X[:first]) else 0, X[first:], na):
                            return True
                        ops.pop()
            if nread == 0:
                # no gadget at all: plain lap
                ops.append(("CLOSE",))
                if rec("M", 0, (), 0, 0, ()):
                    return True
                ops.pop()
            for (p, ta), new in jumps(lst):
                ops.append(("JUMP", p))
                if rec("G", nread, new, m, pk, X, na + ta):
                    return True
                ops.pop()
            for p, new in ljumps(lst):
                ops.append(("LJUMP", p))
                if rec("G", nread, new, m, pk, X, na):
                    return True
                ops.pop()
            if m < MCAP:
                for i, new in stores(lst):
                    ops.append(("STORE", i))
                    if rec("G", nread, new, m + 1, pk, X, na):
                        return True
                    ops.pop()
            if acts:
                last = acts[-1]
                ops.append(("DROP",))
                if rec("G", nread, lst[:last], m, pk, lst[last:] + X, na):
                    return True
                ops.pop()
            if nread < KG and nread < a and len(acts) < KWIN and not (xneedy and acts):
                c = car[nread]
                for j in range(0, m + 1):
                    if m - j > jmax:
                        continue
                    new = ((nread, need[c], m - j, 0),) + (0,) * (g[c] + 3 * j) + lst
                    if len(new) > LMAX:
                        continue
                    ops.append(("ADD", j))
                    if rec("G", nread + 1, new, m - j, pk, X, na):
                        return True
                    ops.pop()
            return False
        if phase == "M":
            if nread == a and not X and all(lst[i][1] == 0 for i in acts) and (pk or m >= 1 or has3(lst)):
                return True
            if nread == a and X and not acts:
                new = tuple((t if t == 0 else (t[0] + a, t[1], t[2], 0)) for t in X) + (0,) * (3 * m) + lst
                if len(new) <= LEND:
                    ops.append(("WRAP", tuple(0 if t == 0 else 1 for t in X)))
                    if rec("W", nread, new, 0, pk, (), na):
                        return True
                    ops.pop()
            for (p, ta), new in jumps(lst):
                ops.append(("JUMP", p))
                if rec("M", nread, new, m, pk, X, na + ta):
                    return True
                ops.pop()
            for p, new in ljumps(lst):
                ops.append(("LJUMP", p))
                if rec("M", nread, new, m, pk, X, na):
                    return True
                ops.pop()
            if m < MCAP:
                for i, new in stores(lst):
                    ops.append(("STORE", i))
                    if rec("M", nread, new, m + 1, pk, X, na):
                        return True
                    ops.pop()
            if acts:
                last = acts[-1]
                t = lst[last]
                tail = len(lst) - 1 - last
                if t[1] == 0:
                    ops.append(("DROP",))
                    if rec("M", nread, lst[:last], m, pk or tail >= 3, X, na):
                        return True
                    ops.pop()
                if len(acts) >= 2:
                    prev = acts[-2]
                    tp = lst[prev]
                    if DEFER and t[3] == 1 and tp[3] == 1 and tp[0] > t[0] and t[1] == 1 and tp[1] == 1 and na + 1 <= budget:
                        ops.append(("DROP2",))
                        if rec("M", nread, lst[:prev], m, pk or tail >= 3 or last - prev - 1 >= 3, X, na + 1):
                            return True
                        ops.pop()
            if len(acts) < KWIN and nread < a:
                c = car[nread]
                for j in range(0, m + 1):
                    if m - j > jmax:
                        continue
                    new = ((nread, need[c], m - j, 1),) + (0,) * (g[c] + 3 * j) + lst
                    if len(new) > LMAX:
                        continue
                    ops.append(("ADD", j))
                    if rec("M", nread + 1, new, m - j, pk, X, na):
                        return True
                    ops.pop()
            return False
        # phase W: the leftover finishes with the left-movers behind it
        if all(lst[i][1] == 0 for i in acts) and (pk or has3(lst)):
            return True
        for (p, ta), new in jumps(lst):
            ops.append(("JUMP", p))
            if rec("W", nread, new, m, pk, X, na + ta):
                return True
            ops.pop()
        for p, new in ljumps(lst):
            ops.append(("LJUMP", p))
            if rec("W", nread, new, m, pk, X, na):
                return True
            ops.pop()
        if acts:
            last = acts[-1]
            if lst[last][1] == 0:
                ops.append(("DROP",))
                if rec("W", nread, lst[:last], m, pk or len(lst) - 1 - last >= 3, X, na):
                    return True
                ops.pop()
        return False

    if rec("G", 0, (), 0, 0, ()):
        return list(ops)
    return None


def ljump_real(R, s):
    # the token at s + 3 jumps left over the three tokens at s, s + 1, s + 2; it must be smaller than all three
    n = R.n
    vals = [R.T(s + i) for i in range(4)]
    if not (vals[3] < vals[0] and vals[3] < vals[1] and vals[3] < vals[2]):
        raise AssertionError("left jump at %d is not perfect" % s)
    new = [vals[3], vals[0], vals[1], vals[2]]
    for i in range(4):
        q = s + i
        R.t[q % n] = new[i] - n * (q // n)
    R.moves += 1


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
        elif op[0] == "LJUMP":
            p = op[1]
            ljump_real(R, S + 3 * m + p)
            lst[p], lst[p + 1], lst[p + 2], lst[p + 3] = lst[p + 3], lst[p], lst[p + 1], lst[p + 2]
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
        elif op[0] == "CLOSE":
            pass
        elif op[0] == "WRAP":
            shape = list(op[1])
            S -= len(shape)
            lst = shape + [0] * (3 * m) + lst
            m = 0
            for i, s in enumerate(shape):
                if (not R.is_L(S + i)) != bool(s):
                    raise AssertionError("wrap: the leftover is not where it should be")
    L = gs.Lift(R.t)
    L.moves = R.moves
    L.typea = R.typea
    gs.sweep_with_pairs(L)
    if not L.is_sorted():
        raise AssertionError("not sorted")
    return L


def parse(line):
    hs = []
    gz = []
    for tok in line.split():
        if ";" in tok:
            x, y = tok.split(";")
            if x.isdigit() and y.isdigit():
                hs.append(int(x))
                gz.append(int(y))
    return hs, gz


def solve_ring(hs, gz, KG, jmax, all_origins=False):
    a = len(hs)
    b = sum(gz)
    hh = [hs[a - 1 - r] for r in range(a)]
    gg = [gz[a - 1 - r] for r in range(a)]
    good = []
    for o in range(a):
        ops = search(hh, gg, o, KG, jmax)
        if ops is None:
            continue
        L = replay(hh, gg, o, ops)
        if 3 * L.moves != a * b - sum(hh) + 2 * L.typea or 2 * L.typea > sum(hh):
            raise AssertionError("wrong count: %d moves, %d of type (a)" % (L.moves, L.typea))
        good.append(a - 1 - o)
        if not all_origins:
            break
    return good


H = [1, 1, 1, 2, 2, 2]
G = [0, 1, 2, 0, 1, 2]


def random_ring(a, rng, b=None):
    while True:
        w = [rng.randrange(6)]
        while len(w) < a:
            c = rng.randrange(6)
            if G[c] <= H[w[-1]] <= G[c] + H[c]:
                w.append(c)
        if not (G[w[0]] <= H[w[-1]] <= G[w[0]] + H[w[0]]):
            continue
        if any(G[w[(i + 1) % a]] == 0 and G[w[(i + 2) % a]] == 0 and H[w[i]] == H[w[(i + 1) % a]] == H[w[(i + 2) % a]] for i in range(a)):
            continue
        bw = sum(G[c] for c in w)
        if bw != (a if b is None else b) or sum((H[c] - bw) % 3 for c in w) % 2:
            continue
        return [H[c] for c in w], [G[c] for c in w]


def main():
    if sys.argv[1] == "-w":
        hs, gz = parse(sys.argv[2])
        KG = int(sys.argv[3]) if len(sys.argv) > 3 else 5
        jmax = int(sys.argv[4]) if len(sys.argv) > 4 else 3
        good = solve_ring(hs, gz, KG, jmax, True)
        print("a=%d b=%d: origins with a verified schedule: %s" % (len(hs), sum(gz), sorted(good)))
        return
    if sys.argv[1] == "-r":
        a = int(sys.argv[2]); count = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
        KG = int(sys.argv[5]) if len(sys.argv) > 5 else 5
        jmax = int(sys.argv[6]) if len(sys.argv) > 6 else 3
        okc = 0; tot = 0; norig = 0
        for _ in range(count):
            hs, gz = random_ring(a, rng)
            good = solve_ring(hs, gz, KG, jmax, True)
            tot += 1; norig += len(good)
            if good:
                okc += 1
            else:
                print("   none:", " ".join("%d;%d" % (x, y) for x, y in zip(hs, gz)))
        print("a=%d: random balanced rings %d, with a verified schedule %d, origins that work %.1f of %d on average" % (a, tot, okc, norig / max(tot, 1), a))
        return
    path = sys.argv[1]
    maxr = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    KG = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    jmax = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    done = 0
    okc = 0
    bad = []
    for line in open(path, encoding="utf-8"):
        hs, gz = parse(line)
        a = len(hs)
        if a < 3:
            continue
        b = sum(gz)
        if sum((x - b) % 3 for x in hs) % 2:
            continue
        done += 1
        if solve_ring(hs, gz, KG, jmax):
            okc += 1
        else:
            bad.append(line.strip())
        if done >= maxr:
            break
    print("rings %d: schedule with a loan (gadget <= %d) found and replayed on real tokens: %d; none: %d" % (done, KG, okc, len(bad)))
    for s in bad[:12]:
        print("   none:", s)


if __name__ == "__main__":
    main()
