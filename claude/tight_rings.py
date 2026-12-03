"""Tight dense rings: a particles, a sites, deficits h_i in {1,2}, gaps g_i with g_i <= h_(i+1) <= g_i + h_i,
sum g = a, sum h even.  For each ring up to rotation: abstract game value with and without the triple hop.
usage: tight_rings.py a"""
import itertools, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game2 as g2

def main():
    a = int(sys.argv[1])
    seen = set(); tot = 0; res = {}
    examples = []
    for h in itertools.product((1, 2), repeat=a):
        if sum(h) % 2:
            continue
        for g in itertools.product((0, 1, 2), repeat=a):
            if sum(g) != a:
                continue
            if any(not (g[i] <= h[(i + 1) % a] <= g[i] + h[i]) for i in range(a)):
                continue
            key = min(tuple((h[(i + r) % a], g[(i + r) % a]) for i in range(a)) for r in range(a))
            if key in seen:
                continue
            seen.add(key); tot += 1
            e = sum(h)
            nu = [(-x) % 3 for x in h]
            v1 = g2.game(nu, list(g), 0, e)
            v2 = g2.game(nu, list(g), 0, e, use_T=False)
            k = ("with T: %s" % ("ok" if v1 is not None else "over"), "without T: %s" % ("ok" if v2 is not None else "over"))
            res[k] = res.get(k, 0) + 1
            if v2 is None and len(examples) < 12:
                examples.append((h, g, v1))
    print("a = %d: %d tight rings" % (a, tot))
    for k in sorted(res):
        print("   ", k, res[k])
    for h, g, v1 in examples:
        print("    needs the triple hop: h=%s g=%s (value with it: %s)" % (h, g, v1))

main()
