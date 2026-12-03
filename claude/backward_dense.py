"""Coverage of the self-sufficient backward schedule on dense rings (same rings as gap_game_dense.py).
usage: backward_dense.py a"""
import itertools, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
import backward_schedule as bs

def main():
    a = int(sys.argv[1]); b = a; n = a + b
    gg.N, gg.A, gg.B = n, a, b
    seen = set(); good = 0; bad = []
    for Lset in itertools.combinations(range(n - 1), b):
        word = "".join("L" if p in Lset else "R" for p in range(n - 1)) + "R"
        rpos = [p for p in range(n) if word[p] == "R"]
        for h in itertools.product(range(1, 4), repeat=a):
            if sum(h) % 2:
                continue
            res = gg.build(word, h)
            if res is None:
                continue
            arr, pi = res
            if any(pi[p] == p for p in range(n)):
                continue
            key = min(tuple(((arr[(p + r) % n] - r) % n) for p in range(n)) for r in range(n))
            if key in seen:
                continue
            seen.add(key)
            gaps = [(rpos[(i + 1) % a] - rpos[i] - 1) % n for i in range(a)]
            if bs.feasible(list(h), gaps) is not None:
                good += 1
            else:
                bad.append((word, h, gaps))
    print("a = b = %d: rings %d, handled by the backward schedule %d, not handled %d" % (a, len(seen), good, len(bad)))
    for w, h, g in bad[:25]:
        print("   ", w, "h =", h, "gaps =", g)

main()
