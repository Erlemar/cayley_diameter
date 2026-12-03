"""Complete history of one positive seam on a labelled ring (asked by Codex, 2026-11-29).
Stages: (1) the ring with source site and target of every token; (2) retyping and p = (b - 4)/3 laps on the real
tokens, every move recorded; (3) the reading stage: moves on the real line that reach the arrangement from which the
seam tester starts (its line at the left end, all other tokens at their final places); (4) the closing moves of the
tester's witness; (5) replay of the whole word from scratch as plain rotations of four neighbouring sites and check
that every token is at its target.  A move "s>" takes the token at site s to site s + 3 (mod n), the tokens at
s + 1, s + 2, s + 3 move one site back; "s<" takes the token at site s + 3 to site s.
usage: ring_history_full.py digits q off tester_ranks witness_moves out.txt [max reading moves=24]"""
import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "lemma23_replay.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
g = {"__name__": "lemma23_replay"}; exec(compile(src, "lemma23_replay", "exec"), g)
nsd = g["nsd"]
digits, q, off = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
tester = [int(x) for x in sys.argv[4].split(",")]; wit = sys.argv[5].split(); OUT = sys.argv[6]
MAXR = int(sys.argv[7]) if len(sys.argv) > 7 else 24
let = [(int(c) // 3 + 1, int(c) % 3) for c in digits]
a = len(let); b = sum(x[1] for x in let); n = a + b; T = 4
assert b % 3 == 1
for i in range(a):
    hp, gp = let[(i - 1) % a]; h, _ = let[i]
    assert gp <= h <= gp + hp, ("not tight at letter", i)
p = (b - T) // 3
w = [let[a - 1 - k] for k in range(a)]
seq, disp = nsd["ring_disp"](w)
arr = [(x + disp[x]) % n for x in range(n)]
Rpos = [x for x in range(n) if seq[x] == "R"]; Lpos = [x for x in range(n) if seq[x] == "L"]
pr = Rpos[q]; first = min(range(b), key=lambda m: (Lpos[m] - pr) % n); pl = Lpos[(first + off) % b]
typ0 = list(seq); typ0[pr] = "L"; typ0[pl] = "R"
s = Rpos[(q - 1) % a]
assert all(typ0[(s + i) % n] == "L" for i in (1, 2, 3))
word = []      # (site, direction)
jr, jl = g["jump_right"], g["jump_left"]
def rec_r(tok, typ, s0, nn): word.append((s0 % nn, ">")); return jr(tok, typ, s0, nn)
def rec_l(tok, typ, s0, nn): word.append((s0 % nn, "<")); return jl(tok, typ, s0, nn)
g["jump_right"], g["jump_left"] = rec_r, rec_l
tok = list(range(n)); typ = list(typ0); lapcount = []
for i in range(p):
    m = g["lap"](tok, typ, n); assert m is not None; lapcount.append(m)
nlap = len(word); assert nlap == sum(lapcount)
base = (s + 4 + 3 * p) % n
rk = [(arr[tok[(base + i) % n]] - base) % n for i in range(n)]
m13 = len(tester)
K = 0
while K < n and rk[K] == K: K += 1      # tokens already final at the left end of the line
model_ok = rk[K:K + 9] == [t + K for t in tester[:9]]
goal = list(range(K)) + [t + K for t in tester] + list(range(m13 + K, n))
pos = {r: i for i, r in enumerate(goal)}
a0 = [pos[r] for r in rk]
def inv(x): return sum(1 for i in range(len(x)) for j in range(i + 1, len(x)) if x[i] > x[j])
def need(v):
    t = (v + 2) // 3
    return t + 1 if (t ^ v) & 1 else t
sys.setrecursionlimit(10000); failed = {}; path = []
def dfs(x, v, rem):
    if v == 0: return True
    if need(v) > rem: return False
    key = tuple(x)
    if failed.get(key, -1) >= rem: return False
    cands = []
    for pp in range(n - 3):
        y = x[pp]; cands.append((sum(-1 if x[pp + i] < y else 1 for i in (1, 2, 3)), pp, 0))
        y = x[pp + 3]; cands.append((sum(-1 if x[pp + i] > y else 1 for i in (0, 1, 2)), pp, 1))
    cands.sort()
    for dl, pp, d in cands:
        if need(v + dl) > rem - 1: continue
        if d == 0: x[pp:pp + 4] = x[pp + 1:pp + 4] + [x[pp]]
        else: x[pp:pp + 4] = [x[pp + 3]] + x[pp:pp + 3]
        ok = dfs(x, v + dl, rem - 1)
        if d == 0: x[pp:pp + 4] = [x[pp + 3]] + x[pp:pp + 3]
        else: x[pp:pp + 4] = x[pp + 1:pp + 4] + [x[pp]]
        if ok: path.append((pp, ">" if d == 0 else "<")); return True
    failed[key] = rem
    return False
v0 = inv(a0); found = None
for M in range(need(v0), MAXR + 1, 2):
    failed.clear(); del path[:]
    if dfs(list(a0), v0, M): found = M; break
out = open(OUT, "w", encoding="utf-8", newline="\n")
def P(sx):
    print(sx); out.write(sx + "\n")
P("RING letters (digit = 3 (h - 1) + g), R_0 .. R_%d: %s; a = %d, b = %d, n = %d sites" % (a - 1, digits, a, b, n))
P("TYPES by site: " + "".join(seq))
P("TARGET site of the token that starts at site i, i = 0 .. n-1: " + ",".join(map(str, arr)))
P("PIVOT rho* = R_%d at site %d; lambda* at site %d (left-mover number %d after rho*); retyped types: %s" % (q, pr, pl, off + 1, "".join(typ0)))
P("LAPS p = %d, moves per lap %s, %d moves" % (p, lapcount, nlap))
P("LINE base site %d; line place i is site (base + i) mod n; ranks (target minus base) by place: %s" % (base, ",".join(map(str, rk))))
P("SHIFT %d tokens at the left end of the line are already final; the tester line sits at places %d .. %d" % (K, K, K + m13 - 1))
P("MODEL the first 9 ranks of the real line equal the closing part of the tester's line: %s" % model_ok)
P("TESTER line ranks: %s" % ",".join(map(str, tester)))
if found is None:
    P("READING no sequence of at most %d moves reaches the tester's arrangement: OBSTRUCTION" % MAXR); out.close(); sys.exit(1)
rmoves = path[::-1]
for pp, d in rmoves: word.append(((base + pp) % n, d))
P("READING %d moves on line places: %s" % (found, " ".join("%d%s" % x for x in rmoves)))
P("READING credit: start 4 + 4 x %d rows read - 3 x %d moves = %d (the tester's state credit was 5)" % (a - (len(tester) - 6), found, 4 + 4 * (a - 7) - 3 * found))
for sx in wit: word.append(((base + K + int(sx[:-1])) % n, sx[-1]))
P("CLOSING %d moves on line places 0 .. %d: %s" % (len(wit), m13 - 1, " ".join(wit)))
P("WORD %d moves in all (laps %d, reading %d, closing %d); type bound floor((ab + 4)/3) = %d" % (len(word), nlap, found, len(wit), (a * b + 4) // 3))
P("WORD by sites: " + " ".join("%d%s" % x for x in word))
# independent replay from scratch: plain rotations on the cycle of sites
t2 = list(range(n))
for s0, d in word:
    i0, i1, i2, i3 = s0 % n, (s0 + 1) % n, (s0 + 2) % n, (s0 + 3) % n
    if d == ">": t2[i0], t2[i1], t2[i2], t2[i3] = t2[i1], t2[i2], t2[i3], t2[i0]
    else: t2[i0], t2[i1], t2[i2], t2[i3] = t2[i3], t2[i0], t2[i1], t2[i2]
srt = all(arr[t2[x]] == x for x in range(n))
P("REPLAY from the start with plain rotations: every token at its target: %s; moves %d <= bound %d: %s" % (srt, len(word), (a * b + 4) // 3, len(word) <= (a * b + 4) // 3))
touched = sorted(set((base + K + int(sx[:-1]) + j) % n for sx in wit for j in range(4)))
P("CLOSING touches sites %s; all inside line places 0 .. %d: %s" % (touched, m13 - 1, all(K <= (x - base) % n < K + m13 for x in touched)))
out.close()
