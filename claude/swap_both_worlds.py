"""All even sets of commuting adjacent swaps on a ring of n = 6M tokens (b = n/2), up to rotation:
is the set sorted in a*b/3 moves by the right-jump construction (swap_general2.solve) or by its mirror image?
Lists the sets that neither handles.   usage: swap_both_worlds.py n [max_e]"""
import itertools
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import swap_general2 as s2


def canon(n, starts):
    best = None
    for r in range(n):
        t = tuple(sorted((p - r) % n for p in starts))
        if best is None or t < best:
            best = t
    return best


def mirror(n, starts):
    # reflect positions p -> -p; the pair (p, p+1) becomes (-p-1, -p)
    return sorted((-p - 1) % n for p in starts)


def main():
    n = int(sys.argv[1])
    b = n // 2
    maxe = int(sys.argv[2]) if len(sys.argv) > 2 else n // 2
    seen = set()
    tot = okj = okk = 0
    bad = []
    for e in range(2, maxe + 1, 2):
        for starts in itertools.combinations(range(n), e):
            if any((starts[(i + 1) % e] - starts[i]) % n < 2 for i in range(e)):
                continue
            c = canon(n, starts)
            if c in seen:
                continue
            seen.add(c)
            tot += 1
            if s2.solve(n, b, list(c)):
                okj += 1
            elif s2.solve(n, n - b, mirror(n, c)):
                okk += 1
            else:
                bad.append(c)
    print("n=%d: %d swap sets up to rotation (even size <= %d); right-jump world %d, mirror only %d, neither %d" % (n, tot, maxe, okj, okk, len(bad)))
    for c in bad[:40]:
        gaps = [(c[(i + 1) % len(c)] - c[i]) % n - 2 for i in range(len(c))]
        print("   free stretches", gaps)


main()
