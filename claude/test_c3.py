"""More parameter variants of the automaton model at ring level (lapc2.py).  usage: test_c3.py a b count seed"""
import random, sys, time
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc2, lapx3
a = int(sys.argv[1]); b = int(sys.argv[2]); count = int(sys.argv[3]); seed = int(sys.argv[4])
rng = random.Random(seed)
rings = [lapx3.random_ring(a, rng, b) for _ in range(count)]
for name, cinit, cmax, lmax, smax, kmov, omax in (("credit to 6", 0, 6, 10, 1, 3, 11), ("credit 2 at start, to 6", 2, 6, 10, 1, 3, 11), ("credit to 7", 0, 7, 10, 1, 3, 11),
                                                   ("credit to 6, list 12", 0, 6, 12, 1, 3, 11), ("credit to 6, 4 right-movers", 0, 6, 10, 1, 4, 11), ("credit to 6, offsets to 14", 0, 6, 10, 1, 3, 14),
                                                   ("credit 4 at start, to 7, list 12", 4, 7, 12, 1, 3, 11)):
    lapc2.CINIT, lapc2.CMAX, lapc2.LMAX, lapc2.SMAX, lapc2.KMOV, lapc2.OMAX = cinit, cmax, lmax, smax, kmov, omax
    t0 = time.time(); ok = 0; nor = 0; bad = []
    for hs, gz in rings:
        good = lapc2.origins(hs, gz)
        ok += 1 if good else 0; nor += len(good)
        if not good:
            bad.append(" ".join("%d;%d" % (x, y) for x, y in zip(hs, gz)))
    print("a=%d b=%d, %-34s: rings %d, with a lap %d, origins %.1f of %d  (%.0f s)" % (a, b, name, count, ok, nor / count, a, time.time() - t0))
    for s in bad[:1]:
        print("     none:", s)
