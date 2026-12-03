"""Swap sets with the lift chosen by the lap itself.

x = rho_b * product of (p, p+1) over disjoint pairs, n = 2a, a = b, 3 | b, even number of pairs.
The ring is given as a cyclic string over P (a swapped pair: left-mover then needy right-mover) and U (a free
token).  The lap reads the tokens from an origin going left.  A free token is typed when it is read: as a
left-mover (it joins the gap of the next right-mover) or as a free right-mover (need 0).  Exactly half of the
free tokens must become right-movers.  The model is the one of lapx3.py (right jumps, store, loan, deferred
pairs for two needy right-movers that entered with at most two left-movers between them).

Every schedule found is replayed on the real lift of the chosen typing, and the lift is checked against the
permutation.

usage: lapx5.py -r a q count seed [KG=5] [JMAX=3] [MCAP=2] [LMAX=16]     random swap sets with q pairs
       lapx5.py -w PUUPUP... [KG] [JMAX] [MCAP] [LMAX]                   one ring (string in position order)
"""
import random
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapreal as lr
import lapx3

sys.setrecursionlimit(1000000)
KWIN = 3
MCAP = 2
LMAX = 16
LEND = 40
GACC = 9          # largest gap that is put in front of one right-mover


def has3(tokens):
    return lapx3.has3(tokens)


def search(seq, KG, jmax):
    """seq: tokens in reading order (going left from the origin): 'R' needy right-mover, 'L' its partner,
    'U' free token.  Returns (ops, typing) or None; typing = list of 'L'/'F' for the U tokens in reading order."""
    N = len(seq)
    nfree = sum(1 for c in seq if c == "U")
    seen = set()
    ops = []
    typing = []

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
            if len(larger) == 1:
                u = w[larger[0]]
                if x[1] == 0 or u[1] == 0:
                    continue
                w[larger[0]] = (u[0], u[1] - 1, u[2], 0)
                nxt = (x[0], x[1] - 1, x[2] + 1, 0)
            yield p, lst[:p] + (w[0], w[1], w[2], nxt) + lst[p + 4:]

    def stores(lst, m):
        if m >= MCAP:
            return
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

    ufrom = [0] * (N + 1)
    for k in range(N - 1, -1, -1):
        ufrom[k] = ufrom[k + 1] + (1 if seq[k] == "U" else 0)

    def rec(phase, pos, acc, nrm, lst, m, pk, X, nF, run=0):
        # pos: tokens read; acc: left-movers read since the last right-mover; nrm: right-movers read;
        # run: typing so far inside the current run of free tokens (0 none, 1 only L, 2 only F, 3 L then F, 4 F then L)
        if nF > nfree // 2 or (nfree - ufrom[pos]) - nF > nfree // 2:
            return False
        key = (phase, pos, acc, lst, m, pk, X, nF, run)
        if key in seen:
            return False
        seen.add(key)
        acts = [i for i, t in enumerate(lst) if t != 0]
        xneedy = any(t != 0 and t[1] for t in X)
        done = pos == N and acc == 0
        if phase == "G":
            if not acts and nrm >= 1 and xneedy:
                first = min(i for i, t in enumerate(X) if t != 0 and t[1])
                if len(lst) <= 5:
                    ops.append(("CLOSE",))
                    if rec("M", pos, acc, nrm, lst, m, 1 if has3(X[:first]) else 0, X[first:], nF, run):
                        return True
                    ops.pop()
            if nrm == 0 and pos == 0:
                ops.append(("CLOSE",))
                if rec("M", pos, acc, nrm, (), 0, 0, (), nF, run):
                    return True
                ops.pop()
        if phase == "M":
            if done and not X and all(lst[i][1] == 0 for i in acts) and (pk or m >= 1 or has3(lst)) and nF * 2 == nfree:
                return True
            if done and X and not acts and nF * 2 == nfree:
                new = tuple((t if t == 0 else (t[0] + N, t[1], t[2], 0)) for t in X) + (0,) * (3 * m) + lst
                if len(new) <= LEND:
                    ops.append(("WRAP", tuple(0 if t == 0 else 1 for t in X)))
                    if rec("W", pos, acc, nrm, new, 0, pk, (), nF, run):
                        return True
                    ops.pop()
        if phase == "W":
            if all(lst[i][1] == 0 for i in acts) and (pk or has3(lst)):
                return True
        for p, new in jumps(lst):
            ops.append(("JUMP", p))
            if rec(phase, pos, acc, nrm, new, m, pk, X, nF, run):
                return True
            ops.pop()
        if phase != "W":
            for i, new in stores(lst, m):
                ops.append(("STORE", i))
                if rec(phase, pos, acc, nrm, new, m + 1, pk, X, nF, run):
                    return True
                ops.pop()
        if acts:
            last = acts[-1]
            t = lst[last]
            tail = len(lst) - 1 - last
            if phase == "G":
                ops.append(("DROP",))
                if rec("G", pos, acc, nrm, lst[:last], m, pk, lst[last:] + X, nF, run):
                    return True
                ops.pop()
            elif t[1] == 0:
                ops.append(("DROP",))
                if rec(phase, pos, acc, nrm, lst[:last], m, pk or tail >= 3, X, nF, run):
                    return True
                ops.pop()
            if phase == "M" and len(acts) >= 2:
                prev = acts[-2]
                tp = lst[prev]
                if t[3] == 1 and tp[3] == 1 and tp[0] > t[0] and t[1] == 1 and tp[1] == 1:
                    ops.append(("DROP2",))
                    if rec("M", pos, acc, nrm, lst[:prev], m, pk or tail >= 3 or last - prev - 1 >= 3, X, nF, run):
                        return True
                    ops.pop()
        # read the next token
        if phase in ("G", "M") and pos < N:
            c = seq[pos]
            if c == "L" or c == "U":
                if acc < GACC and not (c == "U" and run == 3):
                    if c == "U":
                        typing.append("L")
                    nrun = 0 if c == "L" else (1 if run in (0, 1) else 4)
                    if rec(phase, pos + 1, acc + 1, nrm, lst, m, pk, X, nF, nrun):
                        return True
                    if c == "U":
                        typing.pop()
            if c == "R" or c == "U":
                need = 1 if c == "R" else 0
                allowed = len(acts) < KWIN and not (c == "U" and run == 4)
                if phase == "G" and (nrm >= KG or (xneedy and acts)):
                    allowed = False
                if allowed:
                    for j in range(0, m + 1):
                        if m - j > jmax:
                            continue
                        mark = 1 if (need == 1 and phase == "M" and acc <= 2) else 0
                        new = ((nrm, need, m - j, mark),) + (0,) * (acc + 3 * j) + lst
                        if len(new) > LMAX:
                            continue
                        ops.append(("ADD", j, need, acc))
                        if c == "U":
                            typing.append("F")
                        nrun = 0 if c == "R" else (2 if run in (0, 2) else 3)
                        if rec(phase, pos + 1, 0, nrm + 1, new, m - j, pk, X, nF + (1 if c == "U" else 0), nrun):
                            return True
                        if c == "U":
                            typing.pop()
                        ops.pop()
        return False

    if rec("G", 0, 0, 0, (), 0, 0, (), 0):
        return list(ops), list(typing)
    return None


def solve(ring, KG, jmax, all_origins=False):
    """ring: string over P and U in position order.  Returns the list of origins (token index of the wall) that work."""
    # expand to tokens in position order
    toks = []
    for c in ring:
        if c == "P":
            toks += ["L", "R"]
        else:
            toks.append("U")
    n = len(toks)
    if n % 2 or (n // 2) % 3:
        raise ValueError("need n = 2a with 3 | a")
    b = n // 2
    good = []
    for w in range(n):
        # the wall is the token at w, which must be a right-mover: a needy one (or a free token typed F: skipped)
        if toks[w] != "R":
            continue
        # reading order: tokens going left from w - 1, ..., ending with the wall itself
        seq = [toks[(w - 1 - k) % n] for k in range(n)]
        res = search(seq, KG, jmax)
        if res is None:
            continue
        ops, typing = res
        # build the typed ring: position p = (w - 1 - k) % n
        typ = [None] * n
        ti = 0
        for k in range(n):
            p = (w - 1 - k) % n
            if seq[k] == "U":
                typ[p] = typing[ti]; ti += 1
            else:
                typ[p] = seq[k]
        rpos = [p for p in range(n) if typ[p] in "RF"]
        hh = [1 if typ[p] == "R" else 0 for p in rpos]
        gg = [((rpos[(i + 1) % len(rpos)] - rpos[i]) % n) - 1 for i in range(len(rpos))]
        R = lr.Real(hh, gg)
        arr = [R.t[p] % n for p in range(n)]
        # expected permutation in the rotation where rpos[0] is position 0
        wperm = list(range(n))
        for p in range(n):
            if toks[p] == "L" and toks[(p + 1) % n] == "R":
                wperm[p], wperm[(p + 1) % n] = (p + 1) % n, p
        exp = [(wperm[(rpos[0] + i) % n] + b - rpos[0]) % n for i in range(n)]
        if arr != exp:
            raise AssertionError("the lift is not the swap element")
        # the first right-mover read is the one just left of the wall
        first_r = max(i for i in range(len(rpos)) if (w - rpos[i]) % n > 0 and all((w - rpos[i]) % n <= (w - rpos[k]) % n or (w - rpos[k]) % n == 0 for k in range(len(rpos))))
        ops3 = [(op[0], op[1]) if op[0] == "ADD" else op for op in ops]
        L = lapx3.replay(hh, gg, first_r, ops3)
        a_ = len(hh)
        if 3 * L.moves != a_ * b or 2 * L.typea != sum(hh):
            raise AssertionError("wrong count: %d moves" % L.moves)
        good.append(w)
        if not all_origins:
            break
    return good


def main():
    global MCAP, LMAX
    if sys.argv[1] == "-w":
        ring = sys.argv[2]
        KG = int(sys.argv[3]) if len(sys.argv) > 3 else 5
        jmax = int(sys.argv[4]) if len(sys.argv) > 4 else 3
        if len(sys.argv) > 5:
            MCAP = int(sys.argv[5])
        if len(sys.argv) > 6:
            LMAX = int(sys.argv[6])
        good = solve(ring, KG, jmax, True)
        print("ring %s: origins with a verified schedule: %s" % (ring, good))
        return
    a = int(sys.argv[2]); q = int(sys.argv[3]); count = int(sys.argv[4]); rng = random.Random(int(sys.argv[5]))
    KG = int(sys.argv[6]) if len(sys.argv) > 6 else 5
    jmax = int(sys.argv[7]) if len(sys.argv) > 7 else 3
    if len(sys.argv) > 8:
        MCAP = int(sys.argv[8])
    if len(sys.argv) > 9:
        LMAX = int(sys.argv[9])
    n = 2 * a
    okc = 0; bad = []
    for _ in range(count):
        # a random cyclic arrangement of q pairs and n - 2q free tokens
        items = ["P"] * q + ["U"] * (n - 2 * q)
        rng.shuffle(items)
        ring = "".join(items)
        good = solve(ring, KG, jmax)
        if good:
            okc += 1
        else:
            bad.append(ring)
    print("a=b=%d, %d swaps: random swap sets %d, with a verified schedule (lift chosen by the lap) %d" % (a, q, count, okc))
    for r in bad[:5]:
        print("   none:", r)


if __name__ == "__main__":
    main()
