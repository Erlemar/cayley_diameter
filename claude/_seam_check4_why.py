"""Check of seam_lib3 against the true remainder: random tight rings over an alphabet, b = 1 or 2 mod 3.
seam_check4: with the wide variant of seam_lib4 (width 5, need 1 before the block).
usage: seam_check4.py a b count seed [alphabet mask=63] [extra left-movers in the closing part=0]"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.path.insert(0, W)
import seam_lib4 as seam_lib2
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}
exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
ns = g["ns"]
a, b, count, seed = map(int, sys.argv[1:5])
MASK = int(sys.argv[5]) if len(sys.argv) > 5 else 63
assert b % 3 in (1, 2)
TT = 4 if b % 3 == 1 else 5
seam_lib2.T = TT
seam_lib2.NEEDL_EXTRA = int(sys.argv[6]) if len(sys.argv) > 6 else 0
rng = random.Random(seed)
tested = 0
why = {}
same = 0
skipped = 0
rings = 0
shown = 0
tries = 0
while rings < count and tries < 200000:
    tries += 1
    w = ns["random_ring"](a, b, rng)      # reading order: w[k] = letter of the k-th right-mover from the right
    if any(not ((MASK >> ((h - 1) * 3 + gg)) & 1) for h, gg in w):
        continue
    rings += 1
    n = a + b
    p = (b - TT) // 3
    seq, disp = nsd["ring_disp"](w)
    arr = [(x + disp[x]) % n for x in range(n)]
    Rpos = [x for x in range(n) if seq[x] == "R"]
    Lpos = [x for x in range(n) if seq[x] == "L"]
    let = [w[a - 1 - k] for k in range(a)]      # letters of R_0 .. R_(a-1), left to right
    for q in range(a):
        ga = let[(q - 1) % a][1]
        hq, gq = let[q]
        first = min(range(b), key=lambda m: (Lpos[m] - Rpos[q]) % n)
        after = [Lpos[(first + t) % b] for t in range(b)]      # left-movers after rho*, in order
        for off in range(0, TT):
            reg = seam_lib2.closing_region(ga, hq, gq, [let[(q + m) % a] for m in range(1, a - 1)], off, ha=let[(q - 1) % a][0])
            if reg is None:
                continue
            K = reg["K"]
            if K + 3 > a - 1:
                continue
            pr = Rpos[q]
            pl = after[off]
            typ = list(seq)
            typ[pr] = "L"
            typ[pl] = "R"
            lefts = [x for x in range(n) if typ[x] == "L"]
            y = g["remainder"](n, arr, lefts, p)
            if y is None:
                skipped += 1
                continue
            # the cut: after the third left-typed token that follows R_(q-1)
            s = Rpos[(q - 1) % a]
            if not (typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L"):
                skipped += 1
                continue
            wide = reg["wide"]
            if wide:      # R_(q-1) jumps over the block once more
                y = list(y)
                t0, t1, t2, t3 = y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n]
                y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n] = t1, t2, t3, t0
            base = (s + 3) % n if wide else (s + 4) % n
            rk = [(y[(base + i) % n] - base) % n for i in range(n)]
            if max(abs(rk[i] - i) for i in range(n)) >= n // 2:
                skipped += 1
                kk = ("far", "wide" if wide else "plain", "q-2=%d;%d" % let[(q - 2) % a], "q-1=%d;%d" % let[(q - 1) % a])
                why[kk] = why.get(kk, 0) + 1
                continue
            rows = [(let[(q + m) % a][0], let[(q + m) % a][1], None) for m in range(K + 1, a - 1 if wide else a)]      # R_(q+K+1) .. R_(q-1), or .. R_(q-2)
            why[("wide" if wide else "plain", "lines")] = why.get(("wide" if wide else "plain", "lines"), 0) + 1
            res = seam_lib2.build_line(reg, hq, rows)
            tested += 1
            if res is None:
                if shown < 5:
                    shown += 1
                    print("model not defined:", w, q, off)
                continue
            model = res[0]
            m = min(len(model), n) - 4
            if model[:m] == rk[:m]:
                same += 1
                why[("wide" if wide else "plain", "equal")] = why.get(("wide" if wide else "plain", "equal"), 0) + 1
            elif shown < 5:
                shown += 1
                print("DIFFERENT", ",".join("%d%d" % t for t in w), "q", q, "off", off)
                print(" true ", rk)
                print(" model", model)
print("type (%d,%d), alphabet %d: rings %d, lines %d, equal to the remainder (all tokens but the last four) %d, skipped %d" % (a, b, MASK, rings, tested, same, skipped))

print(sorted(why.items()))
