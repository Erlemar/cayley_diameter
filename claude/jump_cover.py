"""Static model of the right-jump pairing game.
Cyclic sequence of budgets delta_i in {1,2,3}.  Token i may phantom-pass its successor x_i in {0,1,2} times and
its second successor y_i in {0,1} times (only if x_i >= 1).  Participations p_i = x_i + y_i + x_{i-1} + y_{i-2}.
Requirement: p_i = delta_i for delta_i in {1,2}; p_i in {0,3} for delta_i = 3.
Lists the cyclic budget sequences (up to rotation) of length a with even sum of required participations that
have no solution.   usage: jump_cover.py amax"""
import itertools
import sys


def solvable(d):
    a = len(d)
    allowed = [({1} if v == 1 else {2} if v == 2 else {0, 3}) for v in d]
    # brute force over (x_i, y_i) with pruning by partial sums
    best = [None]

    def rec(i, xs, ys):
        if i == a:
            for k in range(a):
                p = xs[k] + ys[k] + xs[(k - 1) % a] + ys[(k - 2) % a]
                if p not in allowed[k]:
                    return False
            return True
        for x in (0, 1, 2):
            for y in ((0, 1) if x >= 1 else (0,)):
                xs.append(x); ys.append(y)
                # check token i-? that is fully determined: token k is determined once xs[k], ys[k] known, i.e. k <= i, needs k-1, k-2 known
                ok = True
                k = i
                if k >= 2:
                    p = xs[k] + ys[k] + xs[k - 1] + ys[k - 2]
                    if p not in allowed[k]:
                        ok = False
                if ok and rec(i + 1, xs, ys):
                    return True
                xs.pop(); ys.pop()
        return False

    return rec(0, [], [])


def canon(d):
    a = len(d)
    return min(tuple(d[(i + r) % a] for i in range(a)) for r in range(a))


def main():
    amax = int(sys.argv[1])
    for a in range(3, amax + 1):
        seen = set(); bad = []; tot = 0
        for d in itertools.product((1, 2, 3), repeat=a):
            c = canon(d)
            if c in seen:
                continue
            seen.add(c)
            # parity: sum of p must be even; p = delta for 1,2 and 0 or 3 for delta = 3
            tot += 1
            if not solvable(c):
                bad.append(c)
        print("a=%d: %d cyclic budget sequences, without exact solution: %d" % (a, tot, len(bad)))
        for c in bad[:12]:
            print("    ", c)


main()
