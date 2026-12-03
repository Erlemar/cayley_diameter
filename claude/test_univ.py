"""Random tight rings (3 | b) that start with a universal prefix found by lapcert2f: search a lap with a loan from
that cut (lapc4, all runs) and replay it on real tokens.  usage: test_univ.py prefixdigits count seed seconds"""
import random, sys, time
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc4, lapreal as lr
pre = [int(ch) for ch in sys.argv[1]]; count = int(sys.argv[2]); rng = random.Random(int(sys.argv[3])); budget = float(sys.argv[4])
lapc4.PATL = True; lapc4.KG = len(pre); lapc4.XL = 6; lapc4.KMOV = 3; lapc4.LMAX = 9
H = [1, 1, 1, 2, 2, 2]; G = [0, 1, 2, 0, 1, 2]
def tight(p, c): return G[c] <= H[p] <= G[c] + H[c]
done = 0; ok = 0; t0 = time.time()
while done < count and time.time() - t0 < budget:
    L = rng.randint(6, 12); w = list(pre)
    while len(w) < len(pre) + L:
        c = rng.randrange(6)
        if tight(w[-1], c): w.append(c)
    if not tight(w[-1], w[0]) or sum(G[c] for c in w) % 3 != 0 or sum(G[c] for c in w) < 14:
        continue
    hs = [H[c] for c in w]; gz = [G[c] for c in w]; a = len(w); b = sum(gz)
    lt = list(zip(hs, gz))
    ops = lapc4.search(lt, 0)
    done += 1
    if ops is None:
        print("NO LAP in the ring-level model: %s" % " ".join("%d;%d" % x for x in lt), flush=True); continue
    hh = [hs[a - 1 - r] for r in range(a)]; gg = [gz[a - 1 - r] for r in range(a)]
    R = lr.Real(hh, gg)
    Lf = lapc4.replay(list(R.t), R.carpos[a - 1] + gg[a - 1], ops)
    e = sum(hs)
    assert 3 * Lf.moves == a * b - e + 2 * Lf.minus1 and 2 * Lf.minus1 <= e + 3
    ok += 1
print("prefix %s: rings tested %d, with a lap from that cut replayed on real tokens %d  (%.0f s)" % (sys.argv[1], done, ok, time.time() - t0))
