"""Sweep with deferred pairs (Lemma 18): deterministic algorithm and checks.

State: lifted targets t[p] of a lift; code(p) = number of later smaller tokens.
Algorithm (right jumps only):
  keep a zero packet (three consecutive tokens of code 0) at positions i+1, i+2, i+3; look at the token X at i:
    code 0      : the packet moves one step to the left;
    code >= 3   : X jumps over the packet (perfect);
    code 2      : X is the second member C of a deferred pair (A, C).  A makes perfect jumps over the three tokens
                  right after it while its code is larger than 2; then A jumps over its next three tokens (type
                  (a), the larger one is C), then C jumps over its next three tokens (perfect).
  stop when all codes are 0.
The script runs the algorithm and checks every jump (number of smaller tokens among the three), the potential
rule, and the final state.

usage: gsl_check.py alt n            alternating ring: two pairs at the start, one return, the rest deferred
       gsl_check.py random n samples seed    rings with three free left-movers and pairs of right-movers that
                                             each skip one left-mover
"""
import random
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg


class Lift:
    def __init__(self, t):
        self.t = list(t)
        self.n = len(t)
        self.moves = 0
        self.typea = 0

    def T(self, q):
        n = self.n
        return self.t[q % n] + n * (q // n)

    def setT(self, q, v):
        n = self.n
        self.t[q % n] = v - n * (q // n)

    def code(self, p):
        v = self.T(p)
        return sum(1 for q in range(p + 1, p + 3 * self.n) if self.T(q) < v)

    def jump(self, s, expect):
        """token at s jumps over the next three; expect = number of smaller tokens among them (3 or 2)"""
        v = [self.T(s + i) for i in range(4)]
        sm = sum(1 for x in v[1:] if x < v[0])
        if sm != expect:
            raise RuntimeError("jump at %d: %d smaller tokens, expected %d" % (s, sm, expect))
        if sm == 2:
            j = next(i for i in (1, 2, 3) if v[i] > v[0])
            if self.code(s) % 3 == 0 or self.code(s + j) % 3 == 0:
                raise RuntimeError("potential rule violated at %d" % s)
            self.typea += 1
        for i in range(3):
            self.setT(s + i, v[i + 1])
        self.setT(s + 3, v[0])
        self.moves += 1

    def is_sorted(self):
        return all(self.t[i] == i for i in range(self.n))


def sweep_with_pairs(L, guard=200000):
    """runs the algorithm; returns True if the lift gets sorted"""
    n = L.n
    # find a zero packet
    codes = [L.code(p) for p in range(n)]
    start = None
    for p in range(n):
        if codes[p] == 0 and codes[(p + 1) % n] == 0 and codes[(p + 2) % n] == 0:
            start = p
            break
    if start is None:
        raise RuntimeError("no zero packet")
    i = start - 1                      # position of the token X in front of the packet (packet at i+1..i+3)
    idle = 0
    steps = 0
    while not L.is_sorted():
        steps += 1
        if steps > guard:
            raise RuntimeError("guard")
        h = L.code(i)
        if h == 0:
            i -= 1
            idle += 1
            if idle > 3 * n:
                raise RuntimeError("stuck: all codes around are 0 but not sorted")
            continue
        idle = 0
        if h >= 3:
            L.jump(i, 3)
            i -= 1                     # the packet now sits at i, i+1, i+2 ; next X at i-1
            continue
        if h != 2:
            raise RuntimeError("code %d in front of the packet" % h)
        # X = C with code 2: find A = previous token of positive code
        k = i - 1
        while L.code(k) == 0:
            k -= 1
            if i - k > n:
                raise RuntimeError("no partner")
        while L.code(k) > 2:
            L.jump(k, 3)
            k += 3
        if L.code(k) != 2:
            raise RuntimeError("partner has code %d" % L.code(k))
        # type (a) jump of A, then perfect jump of C
        cpos = next(q for q in range(k + 1, k + 4) if L.T(q) > L.T(k))
        L.jump(k, 2)
        L.jump(cpos - 1, 3)
        # everything from the old position of A up to the old packet now has code 0
        i = k - 1
    return True


def lift_of(arr, left):
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    return [p + e[p] - (n if p in left else 0) for p in range(n)]


def run_alt(n):
    b = n // 2
    arr = [((p ^ 1) + b) % n for p in range(n)]
    left = set(p for p in range(n) if p % 2 == 0)
    L = Lift(lift_of(arr, left))
    l0 = sum(L.code(p) for p in range(n))
    # start gadgets: right-movers at positions 1, 3, 5, 7: P1 over P2, P3 over P4, then P2 returns
    L.jump(1, 2)          # P1 over (l, P2, l)
    L.jump(5, 2)          # P3 over (l, P4, l)
    L.jump(2, 3)          # P2 (now at position 2) over (l, P1, l)
    sweep_with_pairs(L)
    ok = L.is_sorted()
    print("alternating ring n=%d: length %d, moves %d, type (a) %d, sorted %s, waste %d, e = %d" % (
        n, l0, L.moves, L.typea, ok, 3 * L.moves - l0, n // 2))


def run_random(n, samples, seed):
    a = b = n // 2
    gg.N, gg.A, gg.B = n, a, b
    rng = random.Random(seed)
    done = 0
    fails = 0
    tries = 0
    while done < samples and tries < 400000:
        tries += 1
        pos = sorted(rng.sample(range(n - 1), b))
        word = "".join("L" if p in pos else "R" for p in range(n - 1)) + "R"
        if "LLL" not in word:
            continue
        # holes: consecutive pairs of right-movers get h = 1, others 0
        h = [0] * a
        i = 0
        while i + 1 < a:
            if rng.random() < 0.5:
                h[i] = 1
                h[i + 1] = 1
                i += 2
            else:
                i += 1
        if sum(h) == 0:
            continue
        res = gg.build(word, h)
        if res is None:
            continue
        arr, pi = res
        if gg.lmin(arr) != a * b - sum(h):
            continue
        # target gaps of the pairs must be at most 2: check with the final arrangement
        rpos = [p for p in range(n) if word[p] == "R"]
        tg = [(pi[rpos[(k + 1) % a]] - pi[rpos[k]] - 1) % n for k in range(a)]
        if any(h[k] == 1 and h[k + 1] == 1 and tg[k] > 2 for k in range(a - 1)):
            continue
        left = set(p for p in range(n) if word[p] == "L")
        L = Lift(lift_of(arr, left))
        l0 = sum(L.code(p) for p in range(n))
        done += 1
        try:
            sweep_with_pairs(L)
            if not L.is_sorted() or 2 * L.typea != sum(h) or 3 * L.moves - l0 != sum(h):
                fails += 1
                print("   wrong count: %s h=%s" % (word, h))
        except RuntimeError as ex:
            fails += 1
            if fails <= 6:
                print("   failure (%s): %s h=%s tg=%s" % (ex, word, h, tg))
    print("random rings n=%d: %d instances, failures %d" % (n, done, fails))


if __name__ == "__main__":
    if sys.argv[1] == "alt":
        run_alt(int(sys.argv[2]))
    else:
        run_random(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
