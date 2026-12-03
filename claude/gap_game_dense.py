"""Abstract game on dense rings: all fully forced lifts without same-type crossings on a ring with a
right-movers and b = a left-movers (every right-mover skips h_i in {1,2,3} left-movers, every left-mover is
skipped), even total e.  Reports how often the game value of gap_game2 (right-jump world) or of the mirror
game is at most e.   usage: gap_game_dense.py a"""
import itertools, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
import gap_game2 as g2

def mirror_data(word, pi, n, a, b):
    """mirror image: positions reversed, types swapped; returns (needs, gaps) for the mirrored particles
    (the left-movers), or None if the mirrored lift has crossings between its particles' sites"""
    # in the mirror, the particles are the left-movers read from right to left; a left-mover's
    # 'holes' are the right-movers that skip it
    L = [p for p in range(n) if word[p] == "L"][::-1]
    skips = {p: pi[p] - p for p in L}                 # how far pi moves it to the right = number of R's passing it
    nu = [(-skips[p]) % 3 for p in L]      # residue regime of a ring with a = 0 mod 3
    gaps = []
    for idx, p in enumerate(L):
        q = L[(idx + 1) % len(L)]                     # next particle in the mirrored order (to the left)
        gaps.append((p - q - 1) % n)
    return nu, gaps, [skips[p] for p in L]

def main():
    a = int(sys.argv[1]); b = a; n = a + b
    gg.N, gg.A, gg.B = n, a, b
    seen = set(); tab = {}
    shown = 0
    for Lset in itertools.combinations(range(n - 1), b):
        word = "".join("L" if p in Lset else "R" for p in range(n - 1)) + "R"
        rpos = [p for p in range(n) if word[p] == "R"]
        for h in itertools.product(range(1, 4), repeat=a):
            e = sum(h)
            if e % 2:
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
            nu = [(-x) % 3 for x in h]          # residue regime of a ring with b = 0 mod 3
            vJ = g2.game(nu, [g % 3 for g in gaps], sum(g // 3 for g in gaps), e)
            nuK, gapsK, hK = mirror_data(word, pi, n, a, b)
            vK = g2.game(nuK, [g % 3 for g in gapsK], sum(g // 3 for g in gapsK), e)
            k = ("J" if vJ is not None else "-") + ("K" if vK is not None else "-")
            tab[k] = tab.get(k, 0) + 1
            if k == "--" and shown < 10:
                shown += 1
                print("   neither world within e=%d: word %s h=%s" % (e, word, h))
    print("a = b = %d: fully forced crossing-free rings with even e: %d" % (a, len(seen)))
    for k in sorted(tab):
        print("   within budget in", k, ":", tab[k])

main()
