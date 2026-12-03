"""One lap with a leftover: the first right-movers of the lap may be left at the wall with a need, and the
window picks them up again when it has gone round the ring.

Ring in reading order (the order of the lap): letters h;g, g = left-movers between the right-mover and the one
read before it (which stands on its right).

Model: list of tokens (0 = left-mover, (key, need, jumps) = right-mover; a smaller key is older = larger target),
m stored triples, a flag for a packet left behind, the leftover X.
  ADD j      next right-mover enters on the left with its gap plus 3j stored left-movers; it hops over the other
             m - j triples
  JUMP p     perfect (no older right-mover among the next three tokens) or type (a) (exactly one older one, both
             needy, both needs - 1)
  STORE i    three left-movers together go to the store; the right-movers on their left hop once
  DROP       the rightmost right-mover leaves the list with the left-movers behind it.  Need 0: always allowed.
             Need > 0: only among the first D drops.  The first D drops are recorded in X.
  WRAP       after the last letter: the part of X from its leftmost needy right-mover on, and the stored triples,
             are put in front of the list (they stand there in the ring).  The right-movers of X are the youngest.
Accept: every need 0 and a packet (stored, in the list, or left behind).

usage: lapx.py ringfile [maxrings] [D=3] [JMAX=4]     lines of "h;g" tokens (other tokens are ignored)
Every schedule found is replayed on the real lift (lapreal.Real) and must sort it in a*b/3 moves.
"""
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapreal as lr

sys.setrecursionlimit(1000000)
KWIN = 3
MCAP = 2
LMAX = 16
LEND = 24


def search(h, g, o, D, jmax):
    """h, g indexed by right-mover (going right, g = left-movers after it); origin o; order o, o-1, ..."""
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

    def rec(nread, lst, m, pk, X, nx, wrapped):
        key = (nread, lst, m, pk, X, nx, wrapped)
        if key in seen:
            return False
        seen.add(key)
        acts = [i for i, t in enumerate(lst) if t != 0]
        xneedy = any(t != 0 and t[1] for t in X)
        if nread == a and (wrapped or not xneedy) and all(lst[i][1] == 0 for i in acts) and packet(lst, m, pk):
            return True
        # WRAP
        if nread == a and not wrapped and xneedy:
            first = min(i for i, t in enumerate(X) if t != 0 and t[1])
            xn = tuple((t if t == 0 else (t[0] + a, t[1], t[2])) for t in X[first:])
            new = xn + (0,) * (3 * m) + lst
            if len(new) <= LEND:
                ops.append(("WRAP", tuple(0 if t == 0 else 1 for t in xn)))
                if rec(nread, new, 0, pk, (), nx, True):
                    return True
                ops.pop()
        # DROP
        if acts:
            last = acts[-1]
            t = lst[last]
            tail = len(lst) - 1 - last
            if t[1] == 0 or (not wrapped and nx < D):
                ops.append(("DROP",))
                if not wrapped and nx < D:
                    nX = lst[last:] + X
                    nnx = nx + 1
                else:
                    nX = X
                    nnx = nx
                if rec(nread, lst[:last], m, pk or tail >= 3, nX, nnx, wrapped):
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
            nxt = (x[0], x[1], x[2] + 1)
            if len(larger) == 1:
                u = w[larger[0]]
                if x[1] == 0 or u[1] == 0:
                    continue
                w[larger[0]] = (u[0], u[1] - 1, u[2])
                nxt = (x[0], x[1] - 1, x[2] + 1)
            new = lst[:p] + (w[0], w[1], w[2], nxt) + lst[p + 4:]
            ops.append(("JUMP", p))
            if rec(nread, new, m, pk, X, nx, wrapped):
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
                    new = tuple((t if t == 0 else (t[0], t[1], t[2] + 1)) for t in lst[:i]) + lst[i + 3:]
                    ops.append(("STORE", i))
                    if rec(nread, new, m + 1, pk, X, nx, wrapped):
                        return True
                    ops.pop()
                i = j
        # ADD
        if not wrapped and len(acts) < KWIN and nread < a:
            c = car[nread]
            for j in range(0, m + 1):
                if m - j > jmax:
                    continue
                new = ((nread, h[c], m - j),) + (0,) * (g[c] + 3 * j) + lst
                if len(new) > LMAX:
                    continue
                ops.append(("ADD", j))
                if rec(nread + 1, new, m - j, pk, X, nx, wrapped):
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
        elif op[0] == "WRAP":
            shape = list(op[1])
            S -= len(shape)
            lst = shape + [0] * (3 * m) + lst
            m = 0
            for i, s in enumerate(shape):
                if (not R.is_L(S + i)) != bool(s):
                    raise AssertionError("wrap: the leftover is not where it should be")
    R.sweep()
    return R


def parse(line):
    hs = []
    gs = []
    for tok in line.split():
        if ";" in tok:
            x, y = tok.split(";")
            if x.isdigit() and y.isdigit():
                hs.append(int(x))
                gs.append(int(y))
    return hs, gs


def main():
    path = sys.argv[1]
    maxr = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    D = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    jmax = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    done = 0
    okc = 0
    bad = []
    for line in open(path, encoding="utf-8"):
        hs, gs = parse(line)
        a = len(hs)
        if a < 3:
            continue
        b = sum(gs)
        if b % 3 or sum(hs) % 2:
            continue
        # reading order -> right-movers going right: right-mover r <-> letter a - 1 - r
        hh = [hs[a - 1 - r] for r in range(a)]
        gg = [gs[a - 1 - r] for r in range(a)]
        done += 1
        found = False
        for o in range(a):
            ops = search(hh, gg, o, D, jmax)
            if ops is None:
                continue
            R = replay(hh, gg, o, ops)
            if R.moves != a * b // 3 or 2 * R.typea != sum(hh):
                raise AssertionError("wrong count: %d moves, expected %d" % (R.moves, a * b // 3))
            found = True
            break
        if found:
            okc += 1
        else:
            bad.append(line.strip())
        if done >= maxr:
            break
    print("rings %d: schedule with leftover (D=%d) found and replayed on real tokens: %d; none: %d" % (done, D, okc, len(bad)))
    for s in bad[:12]:
        print("   none:", s)


if __name__ == "__main__":
    main()
