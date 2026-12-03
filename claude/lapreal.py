"""End-to-end check of the lap model on real tokens.

For a ring (h_i, g_i) (right-movers going right, h_i = skipped left-movers, g_i = left-movers after right-mover i)
1. a one-lap schedule is searched in the moving-frame model (window of K right-movers, store of triples, returns
   may be left owed), from every origin until one works;
2. the schedule is replayed on the real lift, move by move: every jump must be a perfect right jump or a jump of
   type (a) between two tokens whose codes are not divisible by 3;
3. after the lap all codes must be divisible by 3 and three tokens of code 0 must stand together; the sweep of the
   sweep lemma then sorts the lift with perfect jumps;
4. the total number of moves must be a*b/3.

usage: lapreal.py ringfile [maxrings] [K]      lines "h0 g0 h1 g1 ..."
"""
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg

sys.setrecursionlimit(200000)
MCAP = 2
LMAX = 16          # longest token list kept in the search


def model_search(h, g, o, K):
    """depth-first search for a one-lap schedule.  Token: 0 = left-mover, (k, need) = right-mover that entered as
    number k (k = 0 first, oldest).  Returns the list of operations or None."""
    a = len(h)
    car = [(o - k) % a for k in range(a)]
    seen = set()
    ops = []

    def rec(nread, lst, m):
        key = (nread, lst, m)
        if key in seen:
            return False
        seen.add(key)
        acts = [i for i, t in enumerate(lst) if t != 0]
        if nread == a and all(lst[i][1] == 0 for i in acts):
            pk = m >= 1
            run = 0
            for t in lst:
                if t == 0:
                    run += 1
                    if run >= 3:
                        pk = True
                else:
                    run = 0
            if pk:
                return True
        # RETIRE
        if acts:
            last = acts[-1]
            oldest = min(lst[i][0] for i in acts)
            if lst[last][0] == oldest and lst[last][1] == 0:
                ops.append(("RET1",))
                if rec(nread, lst[:last], m):
                    return True
                ops.pop()
            if len(acts) >= 2:
                x = acts[-2]
                ks = sorted(lst[i][0] for i in acts)
                if lst[x][0] == ks[0] and lst[last][0] == ks[1] and lst[x][1] == 0 and lst[last][1] == 0:
                    ops.append(("RET2",))
                    if rec(nread, lst[:x], m):
                        return True
                    ops.pop()
        # JUMP
        for p in range(len(lst) - 3):
            x = lst[p]
            if x == 0:
                continue
            w = [lst[p + 1], lst[p + 2], lst[p + 3]]
            larger = [i for i in range(3) if w[i] != 0 and w[i][0] < x[0]]
            if len(larger) >= 2:
                continue
            nx = x
            if len(larger) == 1:
                u = w[larger[0]]
                if x[1] == 0 or u[1] == 0:
                    continue
                w[larger[0]] = (u[0], u[1] - 1)
                nx = (x[0], x[1] - 1)
            new = lst[:p] + (w[0], w[1], w[2], nx) + lst[p + 4:]
            ops.append(("JUMP", p))
            if rec(nread, new, m):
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
                if j - i >= 3:
                    ops.append(("STORE", i))
                    if rec(nread, lst[:i] + lst[i + 3:], m + 1):
                        return True
                    ops.pop()
                i = j
        # ADD
        if len(acts) < K and nread < a:
            c = car[nread]
            for j in range(0, m + 1):
                new = ((nread, h[c]),) + (0,) * (g[c] + 3 * j) + lst
                if len(new) > LMAX:
                    continue
                ops.append(("ADD", j))
                if rec(nread + 1, new, m - j):
                    return True
                ops.pop()
        return False

    if rec(0, (), 0):
        return list(ops)
    return None


class Real:
    """the lift of a ring: right-mover i stands behind l_i left-movers and passes the next b - h_i of them;
    its lifted target is its position plus b - h_i; a left-mover moves left by the number of right-movers that
    pass it.  No cut of the ring is involved."""

    def __init__(self, h, g):
        a = len(h); b = sum(g); n = a + b
        self.a, self.b, self.n = a, b, n
        word = []
        for i in range(a):
            word.append("R")
            word.extend("L" * g[i])
        self.carpos = [p for p in range(n) if word[p] == "R"]
        lpos = [p for p in range(n) if word[p] == "L"]
        ell = []                 # number of left-movers before right-mover i
        cnt = 0
        for p in range(n):
            if word[p] == "R":
                ell.append(cnt)
            else:
                cnt += 1
        t = [0] * n
        for i, p in enumerate(self.carpos):
            if not (0 <= h[i] < b):
                raise ValueError("no lift")
            t[p] = p + b - h[i]
        for k, p in enumerate(lpos):
            skip = sum(1 for i in range(a) if (k - ell[i]) % b >= b - h[i])
            t[p] = p - a + skip
        if sorted(x % n for x in t) != list(range(n)) or sum(t[p] - p for p in range(n)) != 0:
            raise ValueError("no lift")
        self.t = t
        self.moves = 0
        self.typea = 0

    def T(self, q):
        n = self.n
        return self.t[q % n] + n * (q // n)

    def code(self, p):
        v = self.T(p)
        return sum(1 for q in range(p + 1, p + 3 * self.n + 1) if self.T(q) < v)

    def jump(self, s, want):
        """right jump of the token at position s (any integer).  want: 'perfect', 'a' or 'any'"""
        n = self.n
        vals = [self.T(s + i) for i in range(4)]
        sm = sum(1 for i in (1, 2, 3) if vals[i] < vals[0])
        if sm == 3:
            kind = "perfect"
        elif sm == 2:
            j = [i for i in (1, 2, 3) if vals[i] > vals[0]][0]
            if self.code(s) % 3 == 0 or self.code(s + j) % 3 == 0:
                raise AssertionError("type (a) jump against the potential rule at %d" % s)
            kind = "a"
            self.typea += 1
        else:
            raise AssertionError("illegal jump at %d" % s)
        if want != "any" and want != kind:
            raise AssertionError("jump at %d is %s, expected %s" % (s, kind, want))
        new = [vals[1], vals[2], vals[3], vals[0]]
        for i in range(4):
            q = s + i
            self.t[q % n] = new[i] - n * (q // n)
        self.moves += 1
        return kind

    def is_L(self, q):
        # a left-mover has a lifted target smaller than its position (it never jumps here)
        return self.T(q) < q

    def sweep(self):
        n = self.n
        codes = [self.code(p) for p in range(n)]
        if any(c % 3 for c in codes):
            raise AssertionError("codes not divisible by 3 before the sweep")
        start = None
        for p in range(n):
            if codes[p] == 0 and codes[(p + 1) % n] == 0 and codes[(p + 2) % n] == 0:
                start = p
                break
        if start is None:
            raise AssertionError("no packet before the sweep")
        i = start - 1
        quiet = 0
        guard = 0
        while quiet < n + 3:
            guard += 1
            if guard > 50 * n * n:
                raise AssertionError("sweep does not end")
            c = self.code(i)
            if c == 0:
                quiet += 1
            else:
                self.jump(i, "perfect")
                quiet = 0
            i -= 1
        if any(self.T(p) != p for p in range(n)):
            raise AssertionError("not sorted after the sweep")


def replay(h, g, o, ops):
    R = Real(h, g)
    a, n = R.a, R.n
    car = [(o - k) % a for k in range(a)]
    lst = []        # model list (tokens: 0 or [k, need]) -- only the shape is needed here
    m = 0
    S = None        # real position of the first stored left-mover (start of the block store + list)
    nread = 0
    # the block store + list ends where the list ends; before the first ADD it is empty and sits at the wall
    for op in ops:
        if op[0] == "ADD":
            j = op[1]
            c = car[nread]
            pc = R.carpos[c]
            # unroll the position: the block must start right after the gap of c
            if S is None:
                S = pc + g[c] + 1
            else:
                # positions decrease as we go left; find the representative of pc just left of S
                while pc + g[c] + 1 < S:
                    pc += n
                while pc + g[c] + 1 > S:
                    pc -= n
                if pc + g[c] + 1 != S:
                    raise AssertionError("block is not where it should be")
            # c hops over the (m - j) triples that stay in the store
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
            # now three left-movers stand at the front of the list
            if lst[0] != 0 or lst[1] != 0 or lst[2] != 0:
                raise AssertionError("store: the triple did not reach the front")
            lst = lst[3:]
            m += 1
        elif op[0] == "RET1":
            last = max(i for i, t in enumerate(lst) if t != 0)
            lst = lst[:last]
        elif op[0] == "RET2":
            acts = [i for i, t in enumerate(lst) if t != 0]
            lst = lst[:acts[-2]]
    R.sweep()
    return R


def main():
    path = sys.argv[1]
    maxr = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    K = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    done = 0; okc = 0; nosched = 0
    for line in open(path, encoding="utf-8"):
        v = [int(x) for x in line.split()]
        if len(v) < 6 or len(v) % 2:
            continue
        h, g = v[0::2], v[1::2]
        a = len(h); b = sum(g)
        if b % 3 or sum(h) % 2:
            continue
        try:
            Real(h, g)
        except ValueError:
            continue
        done += 1
        found = False
        for o in range(a):
            ops = model_search(h, g, o, K)
            if ops is None:
                continue
            R = replay(h, g, o, ops)
            want = a * b // 3
            if R.moves != want or 2 * R.typea != sum(h):
                raise AssertionError("ring %s origin %d: %d moves (expected %d), %d of type (a)" % (line.strip(), o, R.moves, want, R.typea))
            found = True
            break
        if found:
            okc += 1
        else:
            nosched += 1
        if done >= maxr:
            break
    print("rings %d: schedule found, replayed on real tokens and sorted in a*b/3 moves: %d; no one-lap schedule: %d" % (done, okc, nosched))


if __name__ == "__main__":
    main()
