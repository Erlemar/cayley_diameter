"""Optimal monotone sorting word of the thin line of a word of letters (width T), printed move by move.
The line: letters in position order (last letter leftmost), each a right-mover with T - h cells followed by its g
left-movers; EXTRA left-movers at the right end.  usage: line_opt_show.py word [T=4] [extra=4]"""
import sys
word = [int(c) for c in sys.argv[1]]
T = int(sys.argv[2]) if len(sys.argv) > 2 else 4
EXTRA = int(sys.argv[3]) if len(sys.argv) > 3 else 4
def LH(d): return d // 3 + 1 if d < 6 else 0
def LG(d): return d % 3
toks = []; nL = 0; rows = []
for idx in range(len(word) - 1, -1, -1):          # position order: last letter leftmost
    l = word[idx]
    toks.append(("R", idx, T - LH(l)))
    for _ in range(LG(l)):
        toks.append(("L", nL, 0)); nL += 1
for _ in range(EXTRA):
    toks.append(("L", nL, 0)); nL += 1
n = len(toks)
# final order: every right-mover passes its c next left-movers
key = []
lcount = 0
for t in toks:
    if t[0] == "L":
        key.append((lcount, 0, 0)); lcount += 1
    else:
        key.append((lcount + t[2] - 1, 1, -t[1]) if t[2] > 0 else (lcount - 1, 1, -t[1]))
order = sorted(range(n), key=lambda i: key[i])
rank = [0] * n
for r, i in enumerate(order):
    rank[i] = r
start = tuple(rank)
name = {}
for i, t in enumerate(toks):
    name[rank[i]] = ("R%d" % t[1]) if t[0] == "R" else "l"
def inv(s):
    return sum(1 for i in range(n) for j in range(i + 1, n) if s[i] > s[j])
I0 = inv(start)
sys.setrecursionlimit(10000)
best = {}
def moves(s):
    out = []
    for q in range(n - 3):
        a, b, c, d = s[q:q + 4]
        dl = sum(-1 if x < a else 1 for x in (b, c, d))
        if dl in (-3, -1):
            out.append((dl, q, 0, s[:q] + (b, c, d, a) + s[q + 4:]))
        dl = sum(-1 if x > d else 1 for x in (a, b, c))
        if dl in (-3, -1):
            out.append((dl, q, 1, s[:q] + (d, a, b, c) + s[q + 4:]))
    out.sort()
    return out
goal = tuple(range(n))
def dfs(s, iv, depth, bound, path):
    if iv == 0:
        return True
    lb = (iv + 2) // 3
    if depth + lb > bound:
        return False
    if best.get(s, 10 ** 9) <= depth:
        return False
    best[s] = depth
    for dl, q, dr, t in moves(s):
        path.append((q, dr, dl, s))
        if dfs(t, iv + dl, depth + 1, bound, path):
            return True
        path.pop()
    return False
bound = (I0 + 2) // 3
while True:
    best.clear(); path = []
    if dfs(start, I0, 0, bound, path):
        break
    bound += 1
    if bound > I0:
        print("no word"); sys.exit()
print("line of %d tokens, %d cells, optimal monotone word: %d moves (waste %d)" % (n, I0, bound, 3 * bound - I0))
def show(s):
    return " ".join(name[x] for x in s)
print("      " + show(start))
for (q, dr, dl, s) in path:
    a = s[q:q + 4]
    mover = name[a[0]] if dr == 0 else name[a[3]]
    over = [name[x] for x in (a[1:] if dr == 0 else a[:3])]
    kinds = "".join("R" if o.startswith("R") else "l" for o in over)
    print("%-5s %s over %s (%+d)%s" % (mover, "right" if dr == 0 else "left ", " ".join(over), dl, "" if dl == -3 and (("R" in kinds) == mover.startswith("R")) is False else ""))
