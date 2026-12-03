"""Roles of the tokens in an optimal word: per token, own jumps and times it is jumped over, with the tokens named.
usage: word_roles.py ringspec"""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "lift_stats.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "lift_stats", "exec"), ns)
spec = sys.argv[1]
body, rep = (spec.split("x") + ["1"])[:2]
w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
arr = ns["ns"]["build"](w); n = len(arr)
moves = ns["word_of"](arr)
total = ns["lift_of"](n, moves)
typ = ["L" if d < 0 else "R" for d in total]
emin = [(arr[p] - p) % n for p in range(n)]
K = sum(emin) // n
order = sorted(range(n), key=lambda p: -emin[p]); mint = ["R"] * n
for p in order[:K]:
    mint[p] = "L"
name = ["%s%d%s" % (typ[p], p, "*" if typ[p] != mint[p] else "") for p in range(n)]
tok = list(range(n)); own = [0] * n; over = [[0, 0] for _ in range(n)]      # over[t] = [by opposite type, by same type]
print("tokens (start position, * = retyped):", " ".join(name))
for mv in moves:
    s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
    if right:
        j = tok[ps[0]]; others = [tok[ps[i]] for i in (1, 2, 3)]
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = others[0], others[1], others[2], j
    else:
        j = tok[ps[3]]; others = [tok[ps[i]] for i in (0, 1, 2)]
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = j, others[0], others[1], others[2]
    own[j] += 1
    for t in others:
        over[t][0 if typ[t] != typ[j] else 1] += 1
    print("  %-5s jumps %-5s over %s" % (name[j], "right" if right else "left", " ".join(name[t] for t in others)))
print("token: displacement, own jumps, jumped over by the other type, by its own type")
for p in range(n):
    print("  %-5s %4d  own %d  other %d  same %d" % (name[p], total[p], own[p], over[p][0], over[p][1]))
