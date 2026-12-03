"""Theorem A, constructive part.

n = 6M (M >= 2), b = 3M, cells j = 0..2M-1 are the position triples (3j, 3j+1, 3j+2).
For a set C of cells let

    x_C = rho_b * prod_{j in C} (3j, 3j+1)          (arr[p] = (sigma[p] + b) mod n).

Claim:  x_C has a sorting word of exactly 3M^2 + (|C| mod 2) wrapped 4-cycle moves.
Together with the class-flow lower bound this gives d(x_C) = 3M^2 + (|C| mod 2).

Language: a degree-zero affine lift is fixed by choosing b tokens that travel left ("L") and b that travel
right ("R").  code(p) = number of later smaller tokens.  A right jump of a token over three smaller tokens and a
left jump of a token over three larger tokens lower the lift length by 3 (perfect moves).

Gadgets
  pair   two swapped cells j1, j2 = j1 + s.  Lift: first token of each cell L, second token R (code b-1), every
         free token strictly between the two R tokens L.  The R token of j1 jumps right s times; the first s-1
         jumps are perfect, the last one passes (L, L, R token of j2) and lowers the length by 1 only.
         Afterwards both R tokens have codes divisible by 3.
  lone   one swapped cell j whose predecessor cell is not swapped.  Lift (length L(x)+2): all three tokens of
         cell j are L, the last two tokens of cell j-1 are R.
           move 1: the token at 3j+1 jumps left over (3j-2, 3j-1, 3j)        perfect
           move 2: the token now at 3j-1 jumps right over (3j, 3j+1, 3j+2)   length -1
         Afterwards all codes in the gadget are divisible by 3.
  sweep  when all codes are divisible by 3 and three cyclically consecutive codes are 0, the zero packet sweeps
         left; every non-zero code it meets is >= 3 and that token jumps perfectly over the packet.

Selection (odd |C|): the lone cell c_i must have an unswapped predecessor, the other cells are paired
consecutively after it, and the pair spans must sum to at most M-1 so that the L quota b is not exceeded.
Such an index always exists (see THEOREM_A.md); the script asserts it.

The script builds every word, checks every length change, replays the word on the physical permutation with
literal 4-cycle moves and checks the number of moves.   Usage: swap_family.py [maxM]
"""
import itertools
import random
import sys


class Lift:
    """arrangement on Z with lifted targets: tgt[p] for p in [0, n), extension tgt[p+n] = tgt[p] + n"""

    def __init__(self, tgt):
        self.n = len(tgt)
        self.tgt = list(tgt)
        self.moves = []

    def t(self, q):
        n = self.n
        return self.tgt[q % n] + n * (q // n)

    def code(self, p):
        w = self.t(p)
        return sum(1 for q in range(p + 1, p + 3 * self.n) if self.t(q) < w)

    def codes(self):
        return [self.code(p) for p in range(self.n)]

    def length(self):
        return sum(self.codes())

    def _rot(self, s, new_order, d):
        n = self.n
        vals = [self.t(s + i) for i in range(4)]
        new = [vals[k] for k in new_order]
        for i in range(4):
            q = s + i
            self.tgt[q % n] = new[i] - n * (q // n)
        self.moves.append((s % n, d))

    def jump_right(self, s):
        """the token at position s jumps over the next three (left rotation of the window s..s+3)"""
        self._rot(s, (1, 2, 3, 0), 0)

    def jump_left(self, s):
        """the token at position s+3 jumps over the previous three (right rotation of the window s..s+3)"""
        self._rot(s, (3, 0, 1, 2), 1)

    def is_identity(self):
        return all(self.tgt[p] == p for p in range(self.n))


def apply_move(arr, s, d):
    n = len(arr)
    p = [(s + i) % n for i in range(4)]
    v = [arr[q] for q in p]
    new = [v[1], v[2], v[3], v[0]] if d == 0 else [v[3], v[0], v[1], v[2]]
    for q, val in zip(p, new):
        arr[q] = val


def packet_sweep(lift):
    """perfect sorter for a lift whose codes are all divisible by 3 and which has three consecutive zero codes"""
    n = lift.n
    c = lift.codes()
    assert all(v % 3 == 0 for v in c), c
    start = None
    for p in range(n):
        if c[p] == 0 and c[(p + 1) % n] == 0 and c[(p + 2) % n] == 0:
            start = p
            break
    assert start is not None, "no zero packet"
    guard = 0
    while any(c):
        i = (start - 1) % n
        if c[i] != 0:
            assert c[i] >= 3
            lift.jump_right(i)          # codes (h,0,0,0) -> (0,0,0,h-3)
            h = c[i]
            c[i] = 0
            c[(i + 3) % n] = h - 3
        start = i
        guard += 1
        assert guard < 10 * n * n * n
    return lift


def choose_plan(M, cells):
    """returns (lone_cell or None, [(j1, span), ...])"""
    N = 2 * M
    r = len(cells)
    cs = set(cells)
    if r % 2 == 0:
        best = None
        for off in (0, 1):
            ps, tot = [], 0
            for i in range(r // 2):
                j1 = cells[(2 * i + off) % r]
                j2 = cells[(2 * i + 1 + off) % r]
                s = (j2 - j1) % N
                ps.append((j1, s))
                tot += s
            if best is None or tot < best[0]:
                best = (tot, ps)
        if r:
            assert best[0] <= M
        return None, (best[1] if r else [])
    for i in range(r):
        j = cells[i]
        if (j - 1) % N in cs:
            continue
        ps, tot = [], 0
        for t in range((r - 1) // 2):
            j1 = cells[(i + 1 + 2 * t) % r]
            j2 = cells[(i + 2 + 2 * t) % r]
            s = (j2 - j1) % N
            ps.append((j1, s))
            tot += s
        if tot <= M - 1:
            return j, ps
    raise AssertionError(("selection lemma failed", M, cells))


def build_and_sort(M, cells):
    """cells: sorted list of swapped cells.  Returns (number of moves, physical permutation)."""
    n, b = 6 * M, 3 * M
    r = len(cells)
    sig = list(range(n))
    for j in cells:
        sig[3 * j], sig[3 * j + 1] = 3 * j + 1, 3 * j
    x = [(sig[p] + b) % n for p in range(n)]
    lone, pairs = choose_plan(M, cells)
    typ = [None] * n            # 1 = L, 0 = R

    def setp(q, v):
        q %= n
        assert typ[q] is None, ("type clash", M, cells, q)
        typ[q] = v

    if lone is not None:
        for q in (3 * lone, 3 * lone + 1, 3 * lone + 2):
            setp(q, 1)
        setp(3 * lone - 2, 0)
        setp(3 * lone - 1, 0)
    for (j1, s) in pairs:
        j2 = j1 + s
        setp(3 * j1, 1)
        setp(3 * j1 + 1, 0)
        setp(3 * j2, 1)
        setp(3 * j2 + 1, 0)
        for q in range(3 * j1 + 2, 3 * j2):
            setp(q, 1)
    need = b - sum(1 for v in typ if v == 1)
    assert need >= 0 and need % 3 == 0, (M, cells, need)
    origin = 3 * lone + 3 if lone is not None else 0
    free = [q % n for q in range(origin, origin + n) if typ[q % n] is None]
    assert need <= len(free)
    for q in free[:need]:
        typ[q] = 1
    for q in free[need:]:
        typ[q] = 0
    assert sum(typ) == b
    tgt = [sig[p] + b - n * typ[p] for p in range(n)]
    assert sum(tgt[p] - p for p in range(n)) == 0
    lift = Lift(tgt)
    cur = lift.length()
    expect = 9 * M * M - r + (2 if lone is not None else 0)
    assert cur == expect, (cur, expect)

    def step(fn, s, want):
        nonlocal cur
        fn(s)
        new = lift.length()
        assert new - cur == want, ("length change", new - cur, want, M, cells)
        cur = new

    if lone is not None:
        step(lift.jump_left, 3 * lone - 2, -3)
        step(lift.jump_right, 3 * lone - 1, -1)
    for (j1, s) in pairs:
        pos = 3 * j1 + 1
        for k in range(s):
            step(lift.jump_right, pos, -3 if k < s - 1 else -1)
            pos += 3
    packet_sweep(lift)
    assert lift.is_identity()
    arr = list(x)
    for (s, d) in lift.moves:
        apply_move(arr, s, d)
    assert arr == list(range(n)), "physical replay failed"
    return len(lift.moves), x


def main():
    maxM = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tested = 0
    for M in range(2, maxM + 1):
        N = 2 * M
        if N <= 12:
            subsets = [c for r in range(0, N + 1) for c in itertools.combinations(range(N), r)]
        else:
            rnd = random.Random(M)
            subsets = [tuple(sorted(rnd.sample(range(N), rnd.randint(0, N)))) for _ in range(4000)]
        cnt = [0, 0]
        for cells in subsets:
            m, x = build_and_sort(M, list(cells))
            assert m == 3 * M * M + (len(cells) % 2), (M, cells, m)
            cnt[len(cells) % 2] += 1
            tested += 1
        print(f"M={M} n={6*M}: {cnt[0]} even sets sorted in exactly {3*M*M} moves, "
              f"{cnt[1]} odd sets sorted in exactly {3*M*M+1} moves")
    print("total verified:", tested)


if __name__ == "__main__":
    main()
