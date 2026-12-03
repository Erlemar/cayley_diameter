"""Constructive sorter for commuting adjacent swaps in general position (right-jump world, 3 | b).

x = rho_b * prod_j (p_j, p_j + 1),  arr[p] = (pi[p] + b) mod n,  the pairs (p_j, p_j + 1) disjoint.

Lift: token p_j is a left-mover, token p_j + 1 a right-mover with code b - 1 (a needy token).  The swaps are
matched cyclically in consecutive pairs; every free token between the two members of a pair is a left-mover; the
other free tokens are typed so that there are b left-movers in all.

Moves (every length change is asserted):
  hop        a right-mover jumps over three left-movers                      length -3
  pair hop   A (needy) jumps over [s left-movers, C, 2 - s left-movers]      length -1
             then C jumps over the next three tokens (two left-movers and A) length -3
  sweep      all codes divisible by 3 and three consecutive zero codes       length -3 each

Room for a pair hop (two left-movers directly after C) is made by letting the right-movers ahead of C hop,
starting from one that has three left-movers in front of it.

The script checks the number of moves against a b / 3 and replays the word on the permutation.
usage: swap_general.py n b trials seed [max_swaps]
"""
import random
import sys


class St:
    def __init__(self, tgt, typ):
        self.n = len(tgt)
        self.tgt = list(tgt)          # lifted target of the token at position p (period n)
        self.typ = list(typ)          # 1 = left-mover, 0 = right-mover
        self.ident = list(range(self.n))
        self.moves = []
        self.len = self.length()
        self.type2 = 0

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

    def jump_right(self, s, want):
        """token at position s jumps over the next three; want = required change of length"""
        n = self.n
        s %= n
        vals = [self.t(s + i) for i in range(4)]
        ty = [self.typ[(s + i) % n] for i in range(4)]
        ids = [self.ident[(s + i) % n] for i in range(4)]
        order = (1, 2, 3, 0)
        for i in range(4):
            q = s + i
            self.tgt[q % n] = vals[order[i]] - n * (q // n)
            self.typ[q % n] = ty[order[i]]
            self.ident[q % n] = ids[order[i]]
        new = self.length()
        assert new - self.len == want, ("length change", new - self.len, want, s)
        self.len = new
        if want == -1:
            self.type2 += 1
        self.moves.append((s, 0))

    def jump_left(self, s, want):
        """token at position s + 3 jumps over the previous three"""
        n = self.n
        s %= n
        vals = [self.t(s + i) for i in range(4)]
        ty = [self.typ[(s + i) % n] for i in range(4)]
        ids = [self.ident[(s + i) % n] for i in range(4)]
        order = (3, 0, 1, 2)
        for i in range(4):
            q = s + i
            self.tgt[q % n] = vals[order[i]] - n * (q // n)
            self.typ[q % n] = ty[order[i]]
            self.ident[q % n] = ids[order[i]]
        new = self.length()
        assert new - self.len == want, ("length change", new - self.len, want, s)
        self.len = new
        if want == -1:
            self.type2 += 1
        self.moves.append((s, 1))

    def pos(self, ident):
        return self.ident.index(ident)

    def gap(self, p):
        """number of left-movers directly after position p (up to the next right-mover)"""
        g = 0
        while g < self.n and self.typ[(p + 1 + g) % self.n] == 1:
            g += 1
        return g

    def next_right(self, p):
        q = (p + 1) % self.n
        while self.typ[q] == 1:
            q = (q + 1) % self.n
        return q

    def hop(self, ident):
        p = self.pos(ident)
        assert self.typ[p] == 0 and self.gap(p) >= 3
        self.jump_right(p, -3)

    def ensure_gap(self, ident, need, depth=0):
        assert depth <= self.n, "jammed: no right-mover has three left-movers in front of it"
        while self.gap(self.pos(ident)) < need:
            q = self.next_right(self.pos(ident))
            nxt = self.ident[q]
            self.ensure_gap(nxt, 3, depth + 1)
            self.hop(nxt)


def apply_move(arr, s, d):
    n = len(arr)
    p = [(s + i) % n for i in range(4)]
    v = [arr[q] for q in p]
    new = [v[1], v[2], v[3], v[0]] if d == 0 else [v[3], v[0], v[1], v[2]]
    for q, val in zip(p, new):
        arr[q] = val


def sweep(st):
    n = st.n
    c = st.codes()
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
            st.jump_right(i, -3)
            h = c[i]
            c[i] = 0
            c[(i + 3) % n] = h - 3
        start = i
        guard += 1
        assert guard < 10 * n * n * n


def solve(n, b, starts):
    """starts: sorted starts p_j of the swapped pairs (even number).  Returns number of moves."""
    a = n - b
    e = len(starts)
    assert e % 2 == 0 and b % 3 == 0
    pi = list(range(n))
    for p in starts:
        if p == n - 1:
            pi[p], pi[0] = n, -1          # lifted values for the pair that wraps around
        else:
            pi[p], pi[p + 1] = pi[p + 1], pi[p]
    arr = [(pi[p] + b) % n for p in range(n)]
    arcs = [((starts[j] + 2) % n, (starts[(j + 1) % e] - starts[j]) % n - 2) for j in range(e)] if e else []
    typ = [None] * n
    for p in starts:
        typ[p] = 1
        typ[(p + 1) % n] = 0
    best = None
    for off in (0, 1):
        inner = [j for j in range(e) if (j - off) % 2 == 0]
        tot = sum(arcs[j][1] for j in inner)
        if best is None or tot < best[0]:
            best = (tot, off, inner)
    pairs = []
    order = list(range(n))
    if e:
        tot, off, inner = best
        assert tot <= b - e, "quota"
        for j in inner:
            s, f = arcs[j]
            for i in range(f):
                typ[(s + i) % n] = 1
            pairs.append((starts[j] + 1, (starts[(j + 1) % e] + 1) % n))
        order = []
        for j in range(e):
            if j not in inner:
                s, f = arcs[j]
                order.extend((s + i) % n for i in range(f))
    # outer stretches: the right-movers come last (directly before the next swap); a stretch that gets no
    # right-mover must not have length 2 mod 3, so that the gap in front of the next pair is never 0 mod 3
    needL = b - sum(1 for v in typ if v == 1)
    outer = [arcs[j] for j in range(e) if j not in inner] if e else [(0, n)]
    cap = sum(f for s0, f in outer)
    needR = cap - needL
    assert needL >= 0 and needR >= 0, "quota"
    nr = [0] * len(outer)
    for k, (s0, f) in enumerate(outer):          # first one right-mover for every dangerous stretch
        if needR > 0 and f >= 2 and f % 3 == 2:
            nr[k] = 1
            needR -= 1
    for k, (s0, f) in enumerate(outer):          # then fill up, keeping at least two left-movers where possible
        add = min(needR, f - nr[k])
        nr[k] += add
        needR -= add
    assert needR == 0
    for k, (s0, f) in enumerate(outer):
        for i in range(f):
            typ[(s0 + i) % n] = 1 if i < f - nr[k] else 0
    assert sum(typ) == b
    tgt = [pi[p] + b - n * typ[p] for p in range(n)]
    assert sum(tgt[p] - p for p in range(n)) == 0
    st = St(tgt, typ)
    assert st.len == a * b - e, (st.len, a * b - e)
    gaps0 = [st.gap(p) for p in range(n) if st.typ[p] == 0]
    roomy = any(g >= 3 for g in gaps0) or any(st.gap(pc % n) == 2 for (pa, pc) in pairs)
    if not roomy:
        raise AssertionError("jammed at the start")
    # start with a pair that has room, then go leftwards around the ring
    k0 = 0
    for k, (pa, pc) in enumerate(pairs):
        if st.gap(pc % n) >= 2:
            k0 = k
            break
    pairs = [pairs[(k0 - i) % len(pairs)] for i in range(len(pairs))] if pairs else []
    for (pa, pc) in pairs:
        A, C = pa % n, pc % n          # tokens are named by their start position
        while st.gap(st.pos(A)) >= 3:
            st.hop(A)
        s = st.gap(st.pos(A))
        assert st.ident[(st.pos(A) + s + 1) % n] == C and s <= 2
        st.ensure_gap(C, 2)
        st.jump_right(st.pos(A), -1)
        st.jump_right(st.pos(C), -3)
    sweep(st)
    assert all(st.tgt[p] == p for p in range(n))
    assert st.type2 == e // 2
    y = list(arr)
    for (s, d) in st.moves:
        apply_move(y, s, d)
    assert y == list(range(n)), "replay failed"
    assert 3 * len(st.moves) == a * b, (len(st.moves), a * b)
    return len(st.moves)


def main():
    n, b, trials, seed = [int(v) for v in sys.argv[1:5]]
    maxsw = int(sys.argv[5]) if len(sys.argv) > 5 else n // 2
    rng = random.Random(seed)
    ok = jam = quota = 0
    for _ in range(trials):
        e = 2 * rng.randint(1, max(1, maxsw // 2))
        found = False
        for _try in range(200):
            starts = sorted(rng.sample(range(n), e))
            if all((starts[(i + 1) % e] - starts[i]) % n >= 2 for i in range(e)):
                found = True
                break
        if not found:
            continue
        try:
            solve(n, b, starts)
            ok += 1
        except AssertionError as ex:
            msg = str(ex)
            if "jammed" in msg:
                jam += 1
            elif "quota" in msg:
                quota += 1
            else:
                print("FAIL", n, b, starts, ex)
                raise
    print("n=%d b=%d: %d swap sets sorted in a*b/3 = %d moves, jammed %d, quota %d" % (n, b, ok, (n - b) * b // 3, jam, quota))


if __name__ == "__main__":
    main()
