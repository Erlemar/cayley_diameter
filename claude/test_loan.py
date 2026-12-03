"""Real-token check of the loan: rings that have no lap without a loan (test_flat.py) and get one in the C++ model
with a leftover.  lapc4 searches one origin at a time and replays what it finds.
usage: test_loan.py seconds"""
import sys, time, signal
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc4, lapreal as lr
budget = float(sys.argv[1])
def one(name, letters, patl):
    lapc4.PATL = patl; lapc4.KG = 5; lapc4.XL = 6; lapc4.KMOV = 3; lapc4.LMAX = 9
    hs = [h for h, g in letters]; gz = [g for h, g in letters]
    a = len(hs); b = sum(gz)
    hh = [hs[a - 1 - r] for r in range(a)]; gg = [gz[a - 1 - r] for r in range(a)]
    R = lr.Real(hh, gg)
    t0 = time.time(); found = None
    for k0 in range(a):
        lt = [(hs[(k0 + i) % a], gz[(k0 + i) % a]) for i in range(a)]
        ops = lapc4.search(lt, b % 3)
        if ops is not None:
            r0 = (a - 1 - k0) % a
            Lf = lapc4.replay(list(R.t), R.carpos[r0] + gg[r0], ops)
            e = sum(hs)
            assert 3 * Lf.moves == a * b - e + 2 * Lf.minus1 and 2 * Lf.minus1 <= e + lapc4.CINIT
            found = (k0, Lf.moves, Lf.minus1, sum(1 for o in ops if o[0] == "XDROP"))
            break
        if time.time() - t0 > budget:
            break
    print("%s (a=%d b=%d), left jumps %s: %s  (%.0f s)" % (name, a, b, "pattern" if patl else "any three",
          ("origin %d: replayed on real tokens, %d moves, %d of type -1, leftover of %d tokens" % found) if found else "nothing found in the time given", time.time() - t0), flush=True)
one("(2;1)^12", [(2, 1)] * 12, True)
one("(2;1)^18", [(2, 1)] * 18, True)
one("1;0 1;1 1;1 2;0 2;1 2;2 2;1 2;2 1;2 2;1 1;2 1;0-type ring", [(1,0),(1,0),(1,0),(1,1),(1,1),(2,1),(2,1),(2,1),(2,2),(1,2),(2,1),(1,2)], True)
