"""End-to-end replay of Theorem 24 on real tokens.  Random rings with one left-mover in every gap, a = 1 mod 3:
choose a place q and offset whose closing part the table calls universal, do (a-4)/3 laps of right jumps in the
retyped typing, then the moves of an exactly solved line, all on the ring itself; check that the ring is sorted and
that the number of moves is at most floor((a^2+4)/3).
usage: thm24_replay.py a tablefile count seed [seconds=60]"""
import sys, subprocess, random, os
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "lemma23_replay.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
g = {"__name__": "lemma23_replay"}; exec(compile(src, "lemma23_replay", "exec"), g)
nsd = g["nsd"]
a, table, count, seed = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); TL = int(sys.argv[5]) if len(sys.argv) > 5 else 60
n = 2 * a; p = (a - 4) // 3; D = (a * a + 4) // 3; budget = D - p * a
res = {}
for line in open(table, encoding="utf-8"):
    hc, off, hrho, ctx, r = line.split()
    res.setdefault((hc, int(off), int(hrho)), []).append(int(r))
univ = {k for k, v in res.items() if all(r >= 0 for r in v)}
rng = random.Random(seed); done = 0; good = 0; undecided = 0
while done < count:
    hs = [rng.choice((1, 2)) for _ in range(a)]
    w = [(hs[a - 1 - k], 1) for k in range(a)]
    seq, disp = nsd["ring_disp"](w)
    arr = [(x + disp[x]) % n for x in range(n)]
    cand = [(q, off) for q in range(a) for off in (1, 2) if ("".join(str(hs[(q + j) % a]) for j in (1, 2, 3, 4)), off, hs[q]) in univ]
    q, off = rng.choice(cand)
    pr = 2 * q; pl = (2 * (q + off) + 1) % n
    typ0 = list(seq); typ0[pr] = "L"; typ0[pl] = "R"
    # laps on real tokens
    tok = list(range(n)); typ = list(typ0); total = 0; ok = True
    for i in range(p):
        m = g["lap"](tok, typ, n)
        if m is None:
            ok = False; break
        total += m
    if not ok:
        print("lap failed", hs, q, off); done += 1; continue
    # the line: places base, base+1, ... ; rank of a token = its target counted from base
    base = (2 * q + 2 + 3 * p) % n      # after p laps every right-typed token stands 3p places further
    rk = [(arr[tok[(base + i) % n]] - base) % n for i in range(n)]
    try:
        out = subprocess.run([W + "segcost4.exe", "line", ",".join(map(str, rk)), str(budget)], capture_output=True, text=True, timeout=TL, env=dict(os.environ, SEG_PATH="1")).stdout
    except subprocess.TimeoutExpired:
        undecided += 1; done += 1; continue
    lines = out.strip().splitlines()
    M = int(lines[0].split()[0].split("=")[1])
    if M < 0 or len(lines) < 2:
        print("NOT WITHIN THE BUDGET: needs %s place %d offset %d" % ("".join(map(str, hs)), q, off)); done += 1; continue
    path = list(map(int, lines[1].split()[1:]))
    for mv in path:
        pos, d = mv // 2, mv % 2
        s0 = (base + pos) % n
        if d == 0:
            g["jump_right"](tok, typ, s0, n)
        else:
            g["jump_left"](tok, typ, s0, n)
        total += 1
    srt = all(arr[tok[P]] == P for P in range(n))
    done += 1
    if srt and total <= D:
        good += 1
    else:
        print("FAILED: needs %s place %d offset %d: sorted %s, moves %d, bound %d" % ("".join(map(str, hs)), q, off, srt, total, D))
print("a = %d: rings %d, sorted on real tokens within floor((a^2+4)/3) = %d moves: %d, line not solved within the time limit: %d" % (a, done, D, good, undecided))
