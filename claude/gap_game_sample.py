"""Random dense rings for the abstract game: a particles, b = a sites, budgets h_i in {1,2} (tight case) or
{1,2,3}; even total.  Valid rings only (they come from an actual crossing-free fully forced lift).
usage: gap_game_sample.py a samples seed [maxh=2]"""
import random, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
import gap_game2 as g2

def main():
    a, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    maxh = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    b = a; n = a + b
    gg.N, gg.A, gg.B = n, a, b
    rng = random.Random(seed)
    done = 0; bad = 0; hist = {}
    seen = set()
    tries = 0
    while done < samples and tries < samples * 4000:
        tries += 1
        pos = sorted(rng.sample(range(n - 1), b))
        word = "".join("L" if p in pos else "R" for p in range(n - 1)) + "R"
        h = [rng.randint(1, maxh) for _ in range(a)]
        e = sum(h)
        if e % 2:
            continue
        res = gg.build(word, h)
        if res is None:
            continue
        arr, pi = res
        if any(pi[p] == p for p in range(n)):
            continue
        key = (word, tuple(h))
        if key in seen:
            continue
        seen.add(key)
        rpos = [p for p in range(n) if word[p] == "R"]
        gaps = [(rpos[(i + 1) % a] - rpos[i] - 1) % n for i in range(a)]
        nu = [(-x) % 3 for x in h]
        v = g2.game(nu, [g % 3 for g in gaps], sum(g // 3 for g in gaps), e)
        done += 1
        if v is None:
            bad += 1
            print("   over budget: %s h=%s gaps=%s e=%d" % (word, h, gaps, e), flush=True)
        else:
            hist[e - v] = hist.get(e - v, 0) + 1
    print("a = %d, budgets up to %d: %d rings, over budget %d; histogram of (e - value): %s" % (a, maxh, done, bad, dict(sorted(hist.items()))))

main()
