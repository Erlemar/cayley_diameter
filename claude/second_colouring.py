"""Second colouring test for commuting swaps on a rotation, 3 | a and 3 | b.

x_P = rho_b * prod_{p in P} (p, p+1), gaps g_0..g_{q-1} (cyclic, each >= 2), q = |P| divisible by 3.
A word of length L/3 exists only if one can choose u_t in [0, g_t - 2] (number of left-moving free tokens in
gap t) with sum u_t = b - q such that the q defects are equidistributed
   in the first colouring:   class of p_t                      (p_{t+1} - p_t = g_t)
   in the second colouring:  class of p_t + j_t                (j_{t+1} - j_t = 1 + u_t).
usage: second_colouring.py n b results_file     (results from gap_patterns.py)
"""
import itertools
import re
import sys


def feasible(n, b, gaps):
    q = len(gaps)
    pos = [0]
    for g in gaps[:-1]:
        pos.append(pos[-1] + g)
    first = [0, 0, 0]
    for p in pos:
        first[p % 3] += 1
    if len(set(first)) != 1:
        return False, "first"
    need = b - q
    ranges = [range(0, g - 1) for g in gaps]
    for u in itertools.product(*ranges):
        if sum(u) != need:
            continue
        cls = [0, 0, 0]
        c = 0
        for t in range(q):
            cls[c % 3] += 1
            c += gaps[t] + 1 + u[t]
        if len(set(cls)) == 1:
            return True, u
    return False, "second"


def main():
    n, b = int(sys.argv[1]), int(sys.argv[2])
    agree = 0; rows = 0; bad = []
    tally = {}
    for line in open(sys.argv[3], encoding="utf-8"):
        m = re.match(r"gaps=\(([^)]*)\) classes=\(([^)]*)\) d=(\S+) excess=(\S+)", line)
        if not m:
            continue
        gaps = tuple(int(v) for v in m.group(1).split(","))
        ex = m.group(4)
        ok, why = feasible(n, b, gaps)
        rows += 1
        key = (ex, "balanced" if ok else "blocked by " + why)
        tally[key] = tally.get(key, 0) + 1
        if (ex == "0") == ok:
            agree += 1
        else:
            bad.append((gaps, ex, ok, why))
    print("n=%d b=%d patterns=%d  (excess, colouring test): %s" % (n, b, rows, sorted(tally.items())))
    print("test agrees with the exact distance on %d of %d patterns" % (agree, rows))
    for item in bad[:20]:
        print("   disagree:", item)


if __name__ == "__main__":
    main()
