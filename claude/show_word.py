"""Optimal word of a ring from tight2.exe, replayed with token types.  usage: show_word.py ringspec [maxnodes]"""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
spec = sys.argv[1]; maxnodes = sys.argv[2] if len(sys.argv) > 2 else "300000000"
body, rep = (spec.split("x") + ["1"])[:2]
w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
a = len(w); b = sum(g for h, g in w); n = a + b
arr = ns["build"](w)
T = 0
while True:
    out = subprocess.run([W + "tight2.exe", "one", str(n), str(T), ",".join(map(str, arr)), maxnodes], capture_output=True, text=True).stdout
    head = out.splitlines()[0].split(); vals = dict(x.split("=") for x in head if "=" in x); T = int(vals["T"]); L = int(vals["L"])
    if "FOUND" in out:
        break
    T += 2
line = [l for l in out.splitlines() if l.startswith("FOUND")][0]
moves = line.split(":")[1].split()
print("ring", spec, "n", n, "L", L, "d", len(moves), "W", 3 * len(moves) - L)
print("arr", arr)
print("word", " ".join(moves))


def afflen(disp):
    m = len(disp); tot = 0
    for p in range(m):
        for q in range(p + 1, m):
            tot += abs(((q + disp[q]) - (p + disp[p])) // m)
    return tot


# the lift actually travelled by the word: total displacement of each token
pos = list(range(n)); tokat = list(range(n)); total = [0] * n
for mv in moves:
    s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
    ts = [tokat[p] for p in ps]
    if right:
        total[ts[0]] += 3
        for t in ts[1:]:
            total[t] -= 1
        tokat[ps[0]], tokat[ps[1]], tokat[ps[2]], tokat[ps[3]] = ts[1], ts[2], ts[3], ts[0]
    else:
        total[ts[3]] -= 3
        for t in ts[:3]:
            total[t] += 1
        tokat[ps[0]], tokat[ps[1]], tokat[ps[2]], tokat[ps[3]] = ts[3], ts[0], ts[1], ts[2]
e = [(arr[p] - p) % n for p in range(n)]
K = sum(e) // n
order = sorted(range(n), key=lambda p: -e[p])
mind = list(e)
for p in order[:K]:
    mind[p] -= n
print("minimal lift length", afflen(mind), " lift of the word: length", afflen(total), " tokens that differ from the minimal lift:",
      [(p, mind[p], total[p]) for p in range(n) if mind[p] != total[p]])
typ = ["L" if d < 0 else ("R" if d > 0 else "F") for d in total]
tok = list(range(n)); cur = list(total)
print("start ", "".join(typ[t] for t in tok))
for mv in moves:
    s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
    before = afflen(cur)
    if right:
        t0, d0 = tok[ps[0]], cur[ps[0]]
        for i in range(3):
            tok[ps[i]] = tok[ps[i + 1]]; cur[ps[i]] = cur[ps[i + 1]] + 1
        tok[ps[3]] = t0; cur[ps[3]] = d0 - 3
        desc = "%s jumps right over %s" % (typ[t0], "".join(typ[tok[ps[i]]] for i in range(3)))
    else:
        t0, d0 = tok[ps[3]], cur[ps[3]]
        for i in range(3, 0, -1):
            tok[ps[i]] = tok[ps[i - 1]]; cur[ps[i]] = cur[ps[i - 1]] - 1
        tok[ps[0]] = t0; cur[ps[0]] = d0 + 3
        desc = "%s jumps left over %s" % (typ[t0], "".join(typ[tok[ps[i]]] for i in range(1, 4)))
    after = afflen(cur)
    print("%-4s %-28s length %+d   %s" % (mv, desc, after - before, "".join(typ[t] for t in tok)))
assert all(c == 0 for c in cur)
