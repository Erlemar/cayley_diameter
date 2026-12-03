"""Atomic residue game on tight rings, exhaustive and greedy.

Right-movers 0..a-1 (rightwards), need nu_i = h_i (pairings left), s_i = gap after right-mover i modulo 3, and
m = number of free triples of left-movers (hops move triples freely to the left).  A pair op on (i, i+1), both
needy, does  s_(i-1) -= 1, s_(i+1) += 1 (mod 3),  m += [s_(i-1) != 0] - [s_(i+1) != 2]  (values before the op),
and needs a free triple unless s_(i+1) = 2.  m must stay >= 0.
Exhaustive search (memo) decides whether all needs can be served, ending with at most one pair left whose first
half alone leaves a packet (flag END) or with m >= 1.
usage: residue_greedy.py a ringfile [maxrings]"""
import sys
from functools import lru_cache
sys.setrecursionlimit(100000)
a = int(sys.argv[1]); path = sys.argv[2]
maxr = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9

def solve(h, g):
    A = len(h)
    @lru_cache(maxsize=None)
    def rec(nu, s, m):
        if not any(nu):
            return m >= 1
        ok = False
        for i in range(A):
            j = (i + 1) % A
            if nu[i] == 0 or nu[j] == 0:
                continue
            p = (i - 1) % A; q = j
            if m == 0 and s[q] != 2:
                continue
            dm = (1 if s[p] != 0 else 0) - (1 if s[q] != 2 else 0)
            nn = list(nu); nn[i] -= 1; nn[j] -= 1
            # last pair: the first half alone; a packet remains if (gap after C) + st >= 2 or (gap before A) + st >= 3
            if sum(nn) == 0:
                st = s[i]
                gc = s[q] + 3 * m; gp = s[p] + 3 * m if p != q else gc
                if gc + st >= 2 or gp + st >= 3:
                    return True
            if m + dm < 0:
                continue
            ss = list(s)
            if A > 2:
                ss[p] = (ss[p] - 1) % 3; ss[q] = (ss[q] + 1) % 3
            if rec(tuple(nn), tuple(ss), m + dm):
                return True
        return ok
    return rec(tuple(h), tuple(x % 3 for x in g), sum(x // 3 for x in g))

tot = 0; bad = []
for line in open(path, encoding="utf-8"):
    v = [int(x) for x in line.split()]
    if len(v) != 2 * a:
        continue
    h, g = v[0::2], v[1::2]
    if sum(h) % 2:
        continue
    tot += 1
    if not solve(h, g):
        bad.append((h, g))
    if tot >= maxr:
        break
print("a=%d: %d rings with even sum of h, not solvable in the atomic residue game: %d" % (a, tot, len(bad)))
for h, g in bad[:12]:
    print("   h=%s g=%s" % (h, g))
