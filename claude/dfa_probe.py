"""Probe the automaton written by lapfam.exe (lapfam_dfa.txt).
  dfa_probe.py shortest LETTERS U SIGMA   shortest word U x SIGMA over the letters that is rejected (even parity)
  dfa_probe.py period LETTERS WORD        acceptance of WORD^k for k = 1.. (from each rotation)
Letters are digits (h-1)*3+g."""
import sys
from collections import deque
lines = open("C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/lapfam_dfa.txt", encoding="utf-8").read().split("\n")
nd = int(lines[0]); acc = []; par = []; trans = []
for i in range(1, nd + 1):
    v = [int(x) for x in lines[i].split()]
    acc.append(v[0]); par.append(v[1]); trans.append(v[2:8])
def run(q, w):
    for c in w:
        if q < 0:
            return -1
        q = trans[q][int(c)]
    return q
def show(w):
    return " ".join("%d;%d" % (int(c) // 3 + 1, int(c) % 3) for c in w)
mode = sys.argv[1]; LET = sys.argv[2]
if mode == "shortest":
    U, SIG = sys.argv[3], sys.argv[4]
    q0 = run(0, U)
    if q0 < 0:
        print("U not readable"); sys.exit()
    prev = {q0: None}; dq = deque([q0]); hit = None
    while dq:
        q = dq.popleft()
        y = run(q, SIG)
        if y >= 0 and par[y] == 0 and not acc[y]:
            hit = q; break
        for c in LET:
            z = trans[q][int(c)]
            if z >= 0 and z not in prev:
                prev[z] = (q, c); dq.append(z)
    if hit is None:
        print("no rejected word: the seam (%s | %s) is universal" % (show(SIG), show(U)))
    else:
        w = ""; q = hit
        while prev[q] is not None:
            q, c = prev[q][0], prev[q][1]; w = c + w
        print("shortest rejected word: %s | %s | %s   (%d right-movers)" % (show(U), show(w), show(SIG), len(U) + len(w) + len(SIG)))
else:
    WORD = sys.argv[3]; p = len(WORD)
    for r in range(p):
        rot = WORD[r:] + WORD[:r]
        q = 0; res = []
        for k in range(1, 25):
            q = run(q, rot)
            res.append("%d" % (acc[q] if q >= 0 else 0) if (q < 0 or par[q] == 0) else "-")
        print("rotation %s: k = 1..24: %s" % (show(rot), "".join(res)))
