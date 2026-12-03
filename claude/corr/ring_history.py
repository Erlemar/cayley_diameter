"""Ring history for one seam on real tokens (asked by Codex, 2026-11-29).
Ring: right letters given as digits (digit = 3 (h - 1) + g), R_0 .. R_(a-1) from left to right; pivot rho* = R_q;
lambda* = the left-mover number off + 1 after rho*.  Steps, all on labelled sites 0 .. n-1:
  1. the ring: types, displacement and target of every token (retyped_laps.ring_disp);
  2. retyping of rho* and lambda*, then p = (b - 4)/3 laps of right jumps on the real tokens (lemma23_replay.lap);
  3. the line: places base, base + 1, ... (base = cut after the third left-typed token that follows R_(q-1), moved
     3p places by the laps), rank of a token = its target counted from base;
  4. comparison of the first tokens of this real line with a line of the seam tester (ranks given on the command line).
Prints everything needed to replay: token at every site before and after the laps, the lap moves, base, the ranks.
usage: ring_history.py digits q off [tester ranks, comma separated]"""
import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "lemma23_replay.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
g = {"__name__": "lemma23_replay"}; exec(compile(src, "lemma23_replay", "exec"), g)
nsd = g["nsd"]
digits, q, off = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
tester = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else None
let = [(int(c) // 3 + 1, int(c) % 3) for c in digits]      # (h, g) of R_0 .. R_(a-1)
a = len(let); b = sum(x[1] for x in let); n = a + b; T = 4
assert b % 3 == 1, "width four needs b = 1 mod 3"
for i in range(a):      # tightness: g_(i-1) <= h_i <= g_(i-1) + h_(i-1)
    hp, gp = let[(i - 1) % a]; h, _ = let[i]
    assert gp <= h <= gp + hp, ("not a tight ring at letter", i)
p = (b - T) // 3
w = [let[a - 1 - k] for k in range(a)]      # reading order of the library
seq, disp = nsd["ring_disp"](w)
arr = [(x + disp[x]) % n for x in range(n)]      # target site of the token that starts at site x
assert sorted(arr) == list(range(n))
Rpos = [x for x in range(n) if seq[x] == "R"]; Lpos = [x for x in range(n) if seq[x] == "L"]
print("ring: a = %d right-movers, b = %d left-movers, n = %d sites, laps p = %d" % (a, b, n, p))
print("types by site:   " + "".join(seq))
print("target by site:  " + ",".join(map(str, arr)))
pr = Rpos[q]
first = min(range(b), key=lambda m: (Lpos[m] - pr) % n)
pl = Lpos[(first + off) % b]
typ0 = list(seq); typ0[pr] = "L"; typ0[pl] = "R"
print("rho* at site %d (R_%d), lambda* at site %d (left-mover number %d after rho*)" % (pr, q, pl, off + 1))
print("retyped types:   " + "".join(typ0))
s = Rpos[(q - 1) % a]
assert all(typ0[(s + i) % n] == "L" for i in (1, 2, 3)), "the three sites after R_(q-1) are not left-typed"
tok = list(range(n)); typ = list(typ0); total = 0; lapmoves = []
for i in range(p):
    before = list(tok)
    m = g["lap"](tok, typ, n)
    assert m is not None, "lap failed"
    total += m; lapmoves.append(m)
    print("lap %d: %d moves; token by site after it: %s" % (i + 1, m, ",".join(map(str, tok))))
print("laps: %d moves in all (a = %d each expected)" % (total, a))
base = (s + 4 + 3 * p) % n
rk = [(arr[tok[(base + i) % n]] - base) % n for i in range(n)]
kinds = "".join(("R" if typ[(base + i) % n] == "R" else "L") for i in range(n))
inv = sum(1 for i in range(n) for j in range(i + 1, n) if rk[i] > rk[j])
print("line: base site %d; token ids by place: %s" % (base, ",".join(str(tok[(base + i) % n]) for i in range(n))))
print("line kinds by place: " + kinds)
print("line ranks by place: " + ",".join(map(str, rk)))
print("line inversions %d; budget of the line floor((4a + 4)/3) = %d moves; type bound floor((ab + 4)/3) = %d" % (inv, (4 * a + 4) // 3, (a * b + 4) // 3))
print("tokens that are not within n/2 of their target on the line: %d" % sum(1 for i in range(n) if abs(rk[i] - i) >= n // 2))
if tester:
    m = len(tester)
    print("tester line (%d tokens): %s" % (m, ",".join(map(str, tester))))
    print("real line, first %d ranks: %s" % (m, ",".join(map(str, rk[:m]))))
    print("first %d ranks of the real line are a permutation of 0..%d: %s" % (m, m - 1, sorted(rk[:m]) == list(range(m))))
