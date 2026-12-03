"""Ring-level search for exactly the model of lapcdfa.cpp (restricted moves, credit counter), with replay.

Tokens of the list: 0 (code 0), a small code 1..SMAX, or ("B", off) for a right-mover of code b - off.
Moves: see lapcdfa.cpp with RSTR = 2 and BUDG = 1.
  ADD j   the right-mover of the next letter (h; g) enters in front with g + 3j zeros behind it; off = h + 3 (m - j)
  RJUMP   only by a right-mover; length change -3, or -1 if the one larger token passed is a right-mover (credit 2)
  LJUMP   only by a token of code 0, over (right-mover, x, right-mover); x != 0 and length change -3, or x = 0 and
          length change -1 (credit 2)
  STORE   three zeros together, only right-movers on their left; they hop
  DROP    the rightmost token when its code is divisible by 3
The credit grows by h with every letter (at most CMAX is kept).
Used to compare the automaton with real tokens: accepted origins must agree, and every schedule is replayed
(lapc.replay) and finished by the sweep.

usage: lapc2.py dumpfile a b count seed      compares with the automaton dump through xscan.exe
"""
import random
import subprocess
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc
import lapx3
import lapreal as lr

sys.setrecursionlimit(1000000)
KMOV = 3; LMAX = 9; OMAX = 8; MCAP = 1; SMAX = 1; CMAX = 5; OMIN = -8; CINIT = 3
PATL = True       # left jumps only over (right-mover, x, right-mover); False: over any three tokens
NOLEFT = False    # True: no left jumps at all
EAGER_DROP = False   # True: when the rightmost token can be dropped, dropping it is the only move
EAGER_STORE = False  # True: when three zeros can be stored, storing them is the only move (after drops)
BIG = 1000
DUMP = True      # three zeros with only right-movers on their left may be given up for good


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


def search(letters, bmod):
    """letters: list of (h, g) in reading order.  Returns the list of operations or None."""
    N = len(letters)
    seen = set(); ops = []

    def rec(nread, lst, m, pk, tz, cr):
        key = (nread, lst, m, pk, tz, cr)
        if key in seen:
            return False
        seen.add(key)
        L = len(lst)
        if nread == N and all(div3(t, bmod) for t in lst):
            packet = pk or m >= 1
            run = 0
            for t in lst:
                if t == 0:
                    run += 1
                    if run >= 3:
                        packet = True
                else:
                    run = 0
            if packet:
                return True
        if L and div3(lst[-1], bmod):
            ntz = tz + 1 if lst[-1] == 0 else 0
            npk = pk
            if ntz >= 3:
                npk = True; ntz = 0
            if npk:
                ntz = 0
            ops.append(("DROP",))
            if rec(nread, lst[:-1], m, npk, ntz, cr):
                return True
            ops.pop()
            if EAGER_DROP:
                return False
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
                        ops.append(("RJUMP", p))
                        if rec(nread, lst[:p] + tuple(new) + lst[p + 4:], m, pk, tz, cr - (2 if d == -1 else 0)):
                            return True
                        ops.pop()
            if not NOLEFT and tk[3] == 0 and (not PATL or (isinstance(tk[0], tuple) and isinstance(tk[2], tuple))):
                v = 0; w = [val(tk[2]), val(tk[1]), val(tk[0])]; d = 0
                for i in range(3):
                    if w[i] > v:
                        w[i] -= 1; d -= 1
                    else:
                        v += 1; d += 1
                if PATL:
                    ok = (d == -3 and tk[1] != 0) or (d == -1 and tk[1] == 0 and cr >= 2)
                else:
                    # the two tokens that lose 1 must be right-movers when the length drops by 1
                    ok = d == -3 or (d == -1 and cr >= 2 and sum(1 for i, x in enumerate((tk[2], tk[1], tk[0])) if isinstance(x, tuple) and val(x) - 1 == w[i]) == 2)
                if ok:
                    new = [unval(v), unval(w[2]), unval(w[1]), unval(w[0])]
                    if None not in new:
                        ops.append(("LJUMP", p))
                        if rec(nread, lst[:p] + tuple(new) + lst[p + 4:], m, pk, tz, cr - (2 if d == -1 else 0)):
                            return True
                        ops.pop()
        if DUMP:
            for i in range(L - 2):
                if lst[i] == 0 and lst[i + 1] == 0 and lst[i + 2] == 0:
                    if all(isinstance(t, tuple) for t in lst[:i]) and all((not isinstance(t, tuple)) or t[1] - 3 >= OMIN for t in lst[i + 3:]):
                        ops.append(("DUMP", i))
                        if rec(nread, lst[:i] + tuple((("B", t[1] - 3) if isinstance(t, tuple) else t) for t in lst[i + 3:]), m, True, 0, cr):
                            return True
                        ops.pop()
                    break
                if not isinstance(lst[i], tuple) and lst[i] != 0:
                    break
        if m < MCAP:
            for i in range(L - 2):
                if lst[i] == 0 and lst[i + 1] == 0 and lst[i + 2] == 0:
                    if all(isinstance(t, tuple) and t[1] + 3 <= OMAX for t in lst[:i]):
                        ops.append(("STORE", i))
                        if rec(nread, tuple(("B", t[1] + 3) for t in lst[:i]) + lst[i + 3:], m + 1, pk, tz, cr):
                            return True
                        ops.pop()
                        if EAGER_STORE:
                            return False
                    break
                if not isinstance(lst[i], tuple) and lst[i] != 0:
                    break
        if nread < N:
            h, g = letters[nread]
            nbig = sum(1 for t in lst if isinstance(t, tuple))
            if nbig < KMOV:
                for j in range(m + 1):
                    off = h + 3 * (m - j)
                    if off > OMAX or 1 + g + 3 * j + L > LMAX:
                        continue
                    ops.append(("ADDL", j, g))
                    if rec(nread + 1, (("B", off),) + (0,) * (g + 3 * j) + lst, m - j, pk, tz, min(CMAX, cr + h)):
                        return True
                    ops.pop()
        return False

    if rec(0, (), 0, False, 0, CINIT):
        return list(ops)
    return None


def replay3(t, o, ops):
    """as lapc.replay, with DUMP: the zone in front of the list holds nd dumped triples, then m stored triples"""
    R = lapc.Lift(t)
    m = 0; nd = 0
    front = o + 1
    for op in ops:
        if op[0] == "ADD":
            j = op[1]
            pos = front - 1
            c = R.code(pos)
            if c == 0:
                front -= 1
            else:
                for _ in range(nd + m - j):
                    R.jump_right(pos)
                    pos += 3
                front -= 1
                m -= j
        elif op[0] == "RJUMP":
            R.jump_right(front + 3 * (nd + m) + op[1])
        elif op[0] == "LJUMP":
            R.jump_left(front + 3 * (nd + m) + op[1])
        elif op[0] == "STORE" or op[0] == "DUMP":
            i = op[1]
            for q in range(i - 1, -1, -1):
                R.jump_right(front + 3 * (nd + m) + q)
            if op[0] == "STORE":
                m += 1
            else:
                nd += 1
    R.sweep()
    return R


def origins(hs, gz, only=None):
    """hs, gz: letters in reading order.  Returns the reading indices from which a lap is found and replayed."""
    a = len(hs); b = sum(gz); bmod = b % 3
    hh = [hs[a - 1 - r] for r in range(a)]; gg = [gz[a - 1 - r] for r in range(a)]
    R = lr.Real(hh, gg)
    n = a + b
    good = []
    for k0 in (range(a) if only is None else only):
        letters = [(hs[(k0 + i) % a], gz[(k0 + i) % a]) for i in range(a)]
        ops = search(letters, bmod)
        if ops is None:
            continue
        # replay: the first letter read is right-mover a - 1 - k0; the cut is just right of its gap
        r0 = (a - 1 - k0) % a
        cut = R.carpos[r0] + gg[r0]
        tok = []
        for op in ops:
            if op[0] == "ADDL":
                tok += [("ADD", 0)] * op[2] + [("ADD", op[1])]
            else:
                tok.append(op)
        Lf = replay3(list(R.t), cut, tok)
        e = sum(hs)
        if 3 * Lf.moves != a * b - e + 2 * Lf.minus1 or 2 * Lf.minus1 > e + CINIT:
            raise AssertionError("count")
        good.append(k0)
    return good


def main():
    dump = sys.argv[1]; a = int(sys.argv[2]); b = int(sys.argv[3]); count = int(sys.argv[4]); rng = random.Random(int(sys.argv[5]))
    W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
    rings = [lapx3.random_ring(a, rng, b) for _ in range(count)]
    text = "\n".join(" ".join("%d;%d" % (x, y) for x, y in zip(hs, gz)) for hs, gz in rings) + "\n"
    out = subprocess.run([W + "xscan.exe", dump], input=text, capture_output=True, text=True).stdout.splitlines()
    agree = 0; diff = 0
    for (hs, gz), ln in zip(rings, out):
        dfa = sorted(int(x) for x in ln.split(":")[1].split())
        py = sorted(origins(hs, gz))
        if dfa == py:
            agree += 1
        else:
            diff += 1
            if diff <= 3:
                print("DIFFERENT:", " ".join("%d;%d" % (x, y) for x, y in zip(hs, gz)), "automaton", dfa, "search", py)
    print("a=%d b=%d: rings %d, same accepted origins in the automaton and in the search with replay: %d, different: %d" % (a, b, len(rings), agree, diff))


if __name__ == "__main__":
    main()
