"""Test of the universal seams on real tokens.

Random tight block-free rings (3 | b, even sum of h, b >= 12).  For every ring: look for a universal seam (file
written by lapfam.exe) in the cyclic reading word; cut there; search a one-lap schedule in the model with the
bounds of lapfam (window 3, store 2, at most JMAX jumps per right-mover, list of at most 16 tokens); replay it on
the real lift; sweep; check the number of moves a*b/3.

usage: seam_test2.py seamfile a count seed [JMAX=3] [letters=012345]

Retirement rule of lapfam2 with RMODE 1: the rightmost right-mover of the list retires as soon as its need is 0,
whatever its age; a packet left behind counts.
"""
import random
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapreal as lr

sys.setrecursionlimit(400000)
H = [1, 1, 1, 2, 2, 2]; G = [0, 1, 2, 0, 1, 2]
MCAP = 2; LMAX = 16; KWIN = 3


def tight(prev, cur):
    return G[cur] <= H[prev] <= G[cur] + H[cur]


def model_search_j(h, g, o, jmax):
    """as lapreal.model_search, with a bound on the jumps of every right-mover (hops included)"""
    a = len(h)
    car = [(o - k) % a for k in range(a)]
    seen = set(); ops = []

    def rec(nread, lst, m, pk=False):
        key = (nread, lst, m, pk)
        if key in seen:
            return False
        seen.add(key)
        acts = [i for i, t in enumerate(lst) if t != 0]
        if nread == a and all(lst[i][1] == 0 for i in acts):
            pk = pk or m >= 1; run = 0
            for t in lst:
                if t == 0:
                    run += 1
                    if run >= 3:
                        pk = True
                else:
                    run = 0
            if pk:
                return True
        if acts:
            last = acts[-1]
            if lst[last][1] == 0:
                ops.append(("RET1",))
                if rec(nread, lst[:last], m, pk or (len(lst) - 1 - last >= 3)):
                    return True
                ops.pop()
        for p in range(len(lst) - 3):
            x = lst[p]
            if x == 0 or x[2] >= jmax:
                continue
            w = [lst[p + 1], lst[p + 2], lst[p + 3]]
            larger = [i for i in range(3) if w[i] != 0 and w[i][0] < x[0]]
            if len(larger) >= 2:
                continue
            nx = (x[0], x[1], x[2] + 1)
            if len(larger) == 1:
                u = w[larger[0]]
                if x[1] == 0 or u[1] == 0:
                    continue
                w[larger[0]] = (u[0], u[1] - 1, u[2])
                nx = (x[0], x[1] - 1, x[2] + 1)
            new = lst[:p] + (w[0], w[1], w[2], nx) + lst[p + 4:]
            ops.append(("JUMP", p))
            if rec(nread, new, m, pk):
                return True
            ops.pop()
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
                    if rec(nread, new, m + 1, pk):
                        return True
                    ops.pop()
                i = j
        if len(acts) < KWIN and nread < a:
            c = car[nread]
            for j in range(0, m + 1):
                if m - j > jmax:
                    continue
                new = ((nread, h[c], m - j),) + (0,) * (g[c] + 3 * j) + lst
                if len(new) > LMAX:
                    continue
                ops.append(("ADD", j))
                if rec(nread + 1, new, m - j, pk):
                    return True
                ops.pop()
        return False

    if rec(0, (), 0):
        return list(ops)
    return None


def main():
    seamfile = sys.argv[1]; a = int(sys.argv[2]); count = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
    jmax = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    letters = [int(c) for c in (sys.argv[6] if len(sys.argv) > 6 else "012345")]
    seams = {}
    for line in open(seamfile, encoding="utf-8"):
        p = line.split()
        if p:
            seams.setdefault(len(p[0]), {})[p[0]] = int(p[1])
    made = 0; withseam = 0; okc = 0; fails = 0; maxj = 0
    while made < count:
        # random cyclic tight block-free word in reading order
        w = [rng.choice(letters)]
        while len(w) < a:
            c = rng.choice(letters)
            if tight(w[-1], c):
                w.append(c)
        if not tight(w[-1], w[0]):
            continue
        if any(G[w[(i + 1) % a]] == 0 and G[w[(i + 2) % a]] == 0 and H[w[i]] == H[w[(i + 1) % a]] == H[w[(i + 2) % a]] for i in range(a)):
            continue
        b = sum(G[c] for c in w)
        if b % 3 or b < 12 or sum(H[c] for c in w) % 2:
            continue
        made += 1
        s2 = "".join(map(str, w)) * 2
        found = None
        for L, table in sorted(seams.items()):
            for i in range(a):
                f = s2[i:i + L]
                if f in table:
                    found = (i, L, table[f]); break
            if found:
                break
        if not found:
            continue
        withseam += 1
        i, L, LS = found
        # reading position of the first letter of u
        k0 = (i + LS) % a
        # right-movers going right: reading order from origin o0 = a - 1 is w, i.e. right-mover r <-> w[a - 1 - r]
        hh = [H[w[a - 1 - r]] for r in range(a)]
        gg_ = [G[w[a - 1 - r]] for r in range(a)]
        o = (a - 1 - k0) % a
        ops = model_search_j(hh, gg_, o, jmax)
        if ops is None:
            fails += 1
            if fails <= 5:
                print("   FAIL (no schedule from the seam): " + " ".join("%d;%d" % (H[c], G[c]) for c in w), "seam at", i, "length", L)
            continue
        R = lr.replay(hh, gg_, o, ops)
        if R.moves != a * b // 3 or 2 * R.typea != sum(hh):
            fails += 1
            print("   FAIL (wrong count): moves %d expected %d" % (R.moves, a * b // 3))
            continue
        okc += 1
    print("a=%d: rings %d, with a universal seam %d, sorted in a*b/3 moves from the seam %d, failures %d" % (a, made, withseam, okc, fails))


if __name__ == "__main__":
    main()
