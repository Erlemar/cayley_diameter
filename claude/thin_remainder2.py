"""Thin remainders y_s for s < a only: exact waste of y_s against the budget e + delta of x.
usage: thin_remainder2.py a b count seed smax [withx=1]"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "thin_remainder.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns2 = {}; exec(compile(src, "thin_remainder", "exec"), ns2)
ns = ns2["ns"]
a, b, count, seed, smax = (int(x) for x in sys.argv[1:6]); withx = int(sys.argv[6]) if len(sys.argv) > 6 else 1
rng = random.Random(seed); delta = {0: 3, 1: 2, 2: 4}[(a * b) % 3]
tab = {}; worst = None; over = 0; tot = 0
for it in range(count):
    w = ns["random_ring"](a, b, rng); e = sum(h for h, g in w)
    Wx = None
    if withx:
        L, d = ns["exact"](ns["build"](w), 300000000)
        Wx = None if d is None else 3 * d - L
    res = []
    for s in range(1, min(smax, a - 1) + 1):
        if (a - s) % 3:
            continue
        r = ns2["remainder"](w, s)
        if r is None:
            res.append((s, None)); continue
        L2, d2 = ns["exact"](r[0], 300000000)
        res.append((s, None if d2 is None else 3 * d2 - L2))
    vals = [v for s, v in res if v is not None]
    if not vals:
        continue
    best = min(vals); tot += 1
    if best > e + delta:
        over += 1
    key = (Wx, best)
    tab.setdefault(key, []).append((e, res, w))
    if worst is None or best - e > worst[0]:
        worst = (best - e, best, e, res, w)
print("a=%d b=%d, s <= %d: rings %d, least W(y_s) above the budget e+delta of x: %d" % (a, b, smax, tot, over))
for key in sorted(tab, key=lambda t: (-1 if t[0] is None else t[0], t[1])):
    e, res, w = tab[key][0]
    print("  W(x)=%s  min W(y_s)=%2d : %3d   e.g. e=%d  %s" % (key[0], key[1], len(tab[key]), e, " ".join("s%d:%s" % (s, "-" if v is None else v) for s, v in res)))
print("  largest (min W(y_s)) - e:", worst[:3], worst[3])
