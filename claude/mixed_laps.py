"""Mixed laps on real tokens.  For a tight ring and a retyped pair (rho* = right-mover number qi in position order,
lambda* = the left-mover number off+1 on its right): apply pR laps of right jumps and pL laps of left jumps (all
right laps first, or alternating), and compute the exact distance of what is left (tight3.exe).
total = moves of the laps + distance of the rest; compared with the budget and the exact distance of the ring.
usage: mixed_laps.py ringspec qi off"""
import sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "lemma23_replay.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
g = {"__name__": "lemma23_replay"}; exec(compile(src, "lemma23_replay", "exec"), g)
nsd = g["nsd"]; ns3 = g["ns3"]


def lap_left(tok, typ, n):
    """one lap of left jumps: starts with a left-typed token that has three right-typed tokens on its left, then the
    left-typed tokens in their order to the right"""
    start = next((s for s in range(n) if typ[s] == "L" and typ[(s - 1) % n] == "R" and typ[(s - 2) % n] == "R" and typ[(s - 3) % n] == "R"), None)
    if start is None:
        return None
    b = sum(1 for t in typ if t == "L"); moves = 0; pos = start
    for k in range(b):
        if not (typ[pos] == "L" and typ[(pos - 1) % n] == "R" and typ[(pos - 2) % n] == "R" and typ[(pos - 3) % n] == "R"):
            return None
        g["jump_left"](tok, typ, (pos - 3) % n, n); moves += 1
        q = (pos + 1) % n; steps = 0
        while typ[q] != "L" and steps < n:
            q = (q + 1) % n; steps += 1
        pos = q
    return moves


spec, qi, off = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
body, rep = (spec.split("x") + ["1"])[:2]
w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
a = len(w); b = sum(x[1] for x in w); n = a + b
seq, disp = nsd["ring_disp"](w)
arr = [(q + disp[q]) % n for q in range(n)]
budget = (a * b + 4) // 3
Lx, dx, _ = ns3["exact3"](arr)
Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
pr = Rpos[qi]; first = min(range(b), key=lambda m: (Lpos[m] - pr) % n); pl = Lpos[(first + off) % b]
typ0 = list(seq); typ0[pr] = "L"; typ0[pl] = "R"
print("%s a=%d b=%d exact d=%d budget %d, retyped typing %s" % (spec, a, b, dx, budget, "".join(typ0)))
best = None
for order in ("RL", "LR", "alt"):
    for pR in range(0, b // 3 + 1):
        for pL in range(0, a // 3 + 1):
            if 3 * pR + 3 * pL > b + 2:
                continue
            tok = list(range(n)); typ = list(typ0); total = 0; ok = True
            if order == "RL":
                plan = ["R"] * pR + ["L"] * pL
            elif order == "LR":
                plan = ["L"] * pL + ["R"] * pR
            else:
                plan = []; r, l = pR, pL
                while r or l:
                    if r:
                        plan.append("R"); r -= 1
                    if l:
                        plan.append("L"); l -= 1
            for step in plan:
                m = g["lap"](tok, typ, n) if step == "R" else lap_left(tok, typ, n)
                if m is None:
                    ok = False; break
                total += m
            if not ok:
                continue
            rest = [None] * n
            for P in range(n):
                rest[P] = arr[tok[P]]
            Lr, dr, _ = ns3["exact3"](rest)
            tot = total + dr
            if best is None or tot < best[0]:
                best = (tot, order, pR, pL, dr)
            print("   order %-3s right laps %d left laps %d: laps %d + rest %d = %d%s" % (order, pR, pL, total, dr, tot, "  <= budget" if tot <= budget else ""), flush=True)
print("best:", best)
