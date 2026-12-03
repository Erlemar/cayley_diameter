"""One lap on exact codes: a ring-level search that works for ANY lift (same-type crossings, any residues).

A lift is given by its lifted targets t[0..n-1] (t[p + n] = t[p] + n).  code(p) = number of later smaller tokens.
The lap reads the tokens from an origin going left.  State: the exact codes of the tokens in the list (consecutive
tokens of the ring), the number m of stored zero triples in front of the list, a flag for a packet left behind.

Moves (the code rules of Lemma 1 and Lemma 2, so every move is a real move):
  ADD j     the next token enters in front; j stored triples are put between it and the list; it hops over the
            other m - j triples (needs code >= 3 (m - j)); a token of code 0 just joins the front
  RJUMP p   the token at list index p jumps right over the next three tokens: length change -3, or -1 (waste 2)
  LJUMP p   the token at list index p + 3 jumps left over the three tokens before it: length change -3, or -1
  STORE i   three consecutive tokens of code 0 at list indices i..i+2 go to the store; every token on their left in
            the list must have code >= 3 and hops over them
  DROP      the rightmost token of the list leaves it when its code is divisible by 3
Accept: all tokens read, every code in the list divisible by 3, and three consecutive codes 0 somewhere (store,
list, or left behind).  Then the sweep lemma sorts the lift with perfect right jumps.
The waste of the word is (length of the lift - least length) + 2 * (number of moves of length change -1).

Every schedule is replayed on the lifted targets, move by move, and finished by the sweep.
"""
import sys

sys.setrecursionlimit(1000000)
MCAP = 2
LMAX = 14
KMOV = 4          # at most this many tokens of positive code in the list
ALLOW_LEFT = True
RESTR = False     # restricted move set (what a small automaton would allow):
#   left jumps only by a token of code 0; a left jump of length change -1 must pass two tokens of code >= BIGT;
#   right jumps only by tokens of code >= BIGT; a right jump of length change -1 must pass a larger token of
#   code >= BIGT; no small code above SMAXR is ever produced
BIGT = 4
SMAXR = 1


NO_RA = False     # no right jump of length change -1
PAT = False       # left jumps only over (big, small or zero, big) or (big, big, big)


def allowed(c4, new, d, right):
    if not RESTR:
        return True
    if right and d == -1 and NO_RA:
        return False
    if not right and PAT:
        if c4[0] < BIGT or c4[2] < BIGT:
            return False
        if d == -3 and not (c4[1] >= BIGT or 0 < c4[1] <= SMAXR):
            return False
        if d == -1 and c4[1] != 0:
            return False
    if any(0 < x < BIGT and x > SMAXR for x in new):
        return False
    if right:
        if c4[0] < BIGT:
            return False
        if d == -1:
            # the ascended token is the one whose code grew
            grew = [i for i in range(3) if new[i] == c4[i + 1] + 1]
            if len(grew) != 1 or c4[grew[0] + 1] < BIGT:
                return False
        return True
    if c4[3] != 0:
        return False
    if d == -1:
        lost = [i for i in range(3) if new[i + 1] == c4[i] - 1]
        if len(lost) != 2 or any(c4[i] < BIGT for i in lost):
            return False
    return True


def codes_of(t):
    n = len(t)

    def T(q):
        return t[q % n] + n * (q // n)
    return [sum(1 for q in range(p + 1, p + 3 * n) if T(q) < T(p)) for p in range(n)]


def rjump(c4):
    """codes (u, x, y, z) -> the token with code u jumps right; returns (new codes, length change)"""
    u, x, y, z = c4
    d = 0
    out = []
    for w in (x, y, z):
        if u > w:              # descent: (u, w) -> (w, u - 1)
            out.append(w)
            u -= 1
            d -= 1
        else:                  # ascent: (u, w) -> (w + 1, u)
            out.append(w + 1)
            d += 1
    return (out[0], out[1], out[2], u), d


def ljump(c4):
    """codes (x, y, z, v) -> the token with code v jumps left; returns (new codes, length change)"""
    x, y, z, v = c4
    d = 0
    out = []
    for w in (z, y, x):
        if w > v:              # descent: (w, v) -> (v, w - 1)
            out.append(w - 1)
            d -= 1
        else:                  # ascent: (w, v) -> (v + 1, w)
            out.append(w)
            v += 1
            d += 1
    return (v, out[2], out[1], out[0]), d


def has3zero(lst):
    run = 0
    for c in lst:
        if c == 0:
            run += 1
            if run >= 3:
                return True
        else:
            run = 0
    return False


def search(codes, o, wmax):
    """codes: exact codes by position; origin o: reading order o, o-1, ...; wmax: largest number of moves of
    length change -1.  Returns the list of operations or None."""
    n = len(codes)
    order = [(o - k) % n for k in range(n)]
    seen = set()
    ops = []

    def rec(nread, lst, m, pk, tz, w):
        key = (nread, lst, m, pk, tz, w)
        if key in seen:
            return False
        seen.add(key)
        if nread == n and all(c % 3 == 0 for c in lst) and (pk or m >= 1 or has3zero(lst)):
            return True
        L = len(lst)
        # DROP
        if L and lst[-1] % 3 == 0:
            ntz = tz + 1 if lst[-1] == 0 else 0
            ops.append(("DROP",))
            if rec(nread, lst[:-1], m, pk or ntz >= 3, ntz, w):
                return True
            ops.pop()
        # jumps
        for p in range(L - 3):
            c4 = lst[p:p + 4]
            if c4[0] > 0:
                new, d = rjump(c4)
                if (d == -3 or (d == -1 and w < wmax)) and allowed(c4, new, d, True):
                    ops.append(("RJUMP", p))
                    if rec(nread, lst[:p] + new + lst[p + 4:], m, pk, tz, w + (1 if d == -1 else 0)):
                        return True
                    ops.pop()
            if ALLOW_LEFT:
                new, d = ljump(c4)
                if (d == -3 or (d == -1 and w < wmax)) and allowed(c4, new, d, False):
                    ops.append(("LJUMP", p))
                    if rec(nread, lst[:p] + new + lst[p + 4:], m, pk, tz, w + (1 if d == -1 else 0)):
                        return True
                    ops.pop()
        # STORE
        if m < MCAP:
            for i in range(L - 2):
                if lst[i] == 0 and lst[i + 1] == 0 and lst[i + 2] == 0 and all(c >= 3 for c in lst[:i]):
                    ops.append(("STORE", i))
                    if rec(nread, tuple(c - 3 for c in lst[:i]) + lst[i + 3:], m + 1, pk, tz, w):
                        return True
                    ops.pop()
                    break
        # ADD
        if nread < n:
            c = codes[order[nread]]
            if c == 0:
                if L < LMAX:
                    ops.append(("ADD", 0))
                    if rec(nread + 1, (0,) + lst, m, pk, tz, w):
                        return True
                    ops.pop()
            elif sum(1 for x in lst if x > 0) < KMOV:
                for j in range(m + 1):
                    if c < 3 * (m - j) or 1 + 3 * j + L > LMAX:
                        continue
                    ops.append(("ADD", j))
                    if rec(nread + 1, (c - 3 * (m - j),) + (0,) * (3 * j) + lst, m - j, pk, tz, w):
                        return True
                    ops.pop()
        return False

    if rec(0, (), 0, False, 0, 0):
        return list(ops)
    return None


class Lift:
    def __init__(self, t):
        self.t = list(t)
        self.n = len(t)
        self.moves = 0
        self.minus1 = 0

    def T(self, q):
        n = self.n
        return self.t[q % n] + n * (q // n)

    def setT(self, q, v):
        n = self.n
        self.t[q % n] = v - n * (q // n)

    def code(self, p):
        v = self.T(p)
        return sum(1 for q in range(p + 1, p + 3 * self.n) if self.T(q) < v)

    def jump_right(self, s):
        v = [self.T(s + i) for i in range(4)]
        sm = sum(1 for i in (1, 2, 3) if v[i] < v[0])
        if sm == 2:
            self.minus1 += 1
        elif sm != 3:
            raise AssertionError("right jump at %d raises the length" % s)
        for i in range(3):
            self.setT(s + i, v[i + 1])
        self.setT(s + 3, v[0])
        self.moves += 1

    def jump_left(self, s):
        v = [self.T(s + i) for i in range(4)]
        big = sum(1 for i in (0, 1, 2) if v[i] > v[3])
        if big == 2:
            self.minus1 += 1
        elif big != 3:
            raise AssertionError("left jump at %d raises the length" % s)
        self.setT(s, v[3])
        for i in range(3):
            self.setT(s + 1 + i, v[i])
        self.moves += 1

    def sweep(self):
        n = self.n
        cs = [self.code(p) for p in range(n)]
        if any(c % 3 for c in cs):
            raise AssertionError("codes not divisible by 3 before the sweep")
        start = None
        for p in range(n):
            if cs[p] == 0 and cs[(p + 1) % n] == 0 and cs[(p + 2) % n] == 0:
                start = p
                break
        if start is None:
            raise AssertionError("no packet before the sweep")
        i = start - 1
        quiet = 0
        guard = 0
        while quiet < n + 3:
            guard += 1
            if guard > 60 * n * n:
                raise AssertionError("sweep does not end")
            if self.code(i) == 0:
                quiet += 1
            else:
                self.jump_right(i)
                quiet = 0
            i -= 1
        if any(self.T(p) != p for p in range(n)):
            raise AssertionError("not sorted after the sweep")


def replay(t, o, ops):
    """replays the operations on the lifted targets; returns the Lift after the final sweep"""
    R = Lift(t)
    n = R.n
    nread = 0
    L = 0                 # tokens in the list
    m = 0
    front = o + 1         # real position of the first token of the block (store + list); the block is [front, ...)
    lst = []              # codes are not needed: only the number of tokens and where the zeros are
    for op in ops:
        if op[0] == "ADD":
            j = op[1]
            pos = front - 1                       # the new token stands just in front of the block
            c = R.code(pos)
            if c == 0:
                # joins the front of the list: the store moves one step to the left as a block of zeros
                front -= 1
                L += 1
            else:
                for _ in range(m - j):
                    R.jump_right(pos)
                    pos += 3
                front -= 1
                m -= j
                L += 1 + 3 * j
            nread += 1
        elif op[0] == "RJUMP":
            R.jump_right(front + 3 * m + op[1])
        elif op[0] == "LJUMP":
            R.jump_left(front + 3 * m + op[1])
        elif op[0] == "STORE":
            i = op[1]
            for q in range(i - 1, -1, -1):
                R.jump_right(front + 3 * m + q)
            m += 1
            L -= 3
        elif op[0] == "DROP":
            L -= 1
    R.sweep()
    return R


def lift_min_length(arr):
    """least lift length of a permutation (the K largest displacements go left; ties do not matter for the length)"""
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    K = sum(e) // n
    order = sorted(range(n), key=lambda p: -e[p])
    left = set(order[:K])
    t = [p + e[p] - (n if p in left else 0) for p in range(n)]
    return sum(codes_of(t)), K


def solve(t, wmax, all_origins=False, extra_len=0):
    """searches a lap from every origin; every schedule is replayed.  Returns the origins that work."""
    n = len(t)
    cs = codes_of(t)
    l = sum(cs)
    good = []
    for o in range(n):
        ops = search(cs, o, wmax)
        if ops is None:
            continue
        R = replay(t, o, ops)
        if 3 * R.moves != l + 2 * R.minus1:
            raise AssertionError("count: %d moves, length %d, %d moves of change -1" % (R.moves, l, R.minus1))
        good.append((o, R.moves, R.minus1))
        if not all_origins:
            break
    return good
