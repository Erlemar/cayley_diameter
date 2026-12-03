"""Check of seam_lib.build_line against the true remainder: random rings with one left-mover in every gap."""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.path.insert(0, W)
import seam_lib
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
a, count, seed = map(int, sys.argv[1:4]); rng = random.Random(seed); tested = 0; same = 0
assert a % 3 == 1
for it in range(count):
    hs = [rng.choice([1, 2]) for _ in range(a)]      # h of R_0 .. R_(a-1), left to right
    w = [(hs[a - 1 - k], 1) for k in range(a)]      # reading order: the last right-mover first
    n = 2 * a; p = (a - 4) // 3
    seq, disp = nsd["ring_disp"](w)
    arr = [(x + disp[x]) % n for x in range(n)]
    for q in range(a):
        for off in (1, 2):
            pr = 2 * q; pl = (2 * (q + off) + 1) % n
            typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
            lefts = [x for x in range(n) if typ[x] == "L"]
            y = g["remainder"](n, arr, lefts, p)
            if y is None:
                continue
            base = (2 * q + 2) % n      # the place after l_q
            rk = [None] * n
            for P in range(n):
                rk[(P - base) % n] = (y[P] - base) % n
            # the line without its last four tokens (R_(q-1) and the block) is not what build_line gives; build all rows fresh
            rows = [(hs[(q + 5 + j) % a], None) for j in range(a - 5)]      # R_(q+5) .. R_(q-1)
            res = seam_lib.build_line(tuple(hs[(q + j) % a] for j in (1, 2, 3, 4)), off, hs[q], rows)
            tested += 1
            if res is None:
                continue
            model = res[0]
            # the model line ends with l_(q-1) and three more left-movers; the true line ends with l_(q-1), rho*, l_q
            if model[:n - 3] == rk[:n - 3]:
                same += 1
            elif same + 3 > tested:
                print("DIFFERENT", hs, q, off); print(" true ", rk); print(" model", model)
print("a = %d: lines %d, equal to the remainder (all tokens but the last three) %d" % (a, tested, same))
