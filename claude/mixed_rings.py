"""Rings with rows that skip nobody (h = 0) mixed with rows that skip 1 or 2: does the retyped lap route stay within
the budget?  A ring word is a list of letters (h; g) in reading order; letter k stands on the left of letter k-1,
g_k = left-movers between them.  Valid: h_(k-1) <= g_k + h_k (no same-type crossing).  Here also g_k <= h_(k-1)
(every left-mover is skipped), so the only departure from a tight ring is h = 0.
usage: mixed_rings.py a b count seed [share of rows with h = 0 = 0.3] [T = 4]"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}
exec(compile(src, "retyped_laps", "exec"), g)
a, b, count, seed = map(int, sys.argv[1:5])
share = float(sys.argv[5]) if len(sys.argv) > 5 else 0.3
T = int(sys.argv[6]) if len(sys.argv) > 6 else 4
rng = random.Random(seed)


def random_word():
    for _ in range(100000):
        hs = [0 if rng.random() < share else rng.choice((1, 2)) for _ in range(a)]
        if all(h == 0 for h in hs):
            continue
        gs = []
        for k in range(a):
            hp = hs[(k - 1) % a]                      # the right neighbour
            lo = max(0, hp - hs[k]); hi = hp
            gs.append(rng.randint(lo, hi))
        if sum(gs) != b:
            continue
        # no block: three neighbouring right-movers with nobody between them and the same need
        if any(gs[k] == 0 and gs[(k - 1) % a] == 0 and hs[k] == hs[(k - 1) % a] == hs[(k - 2) % a] for k in range(a)):
            continue
        return [(hs[k], gs[k]) for k in range(a)]
    return None


bad = 0; done = 0; zero_rows = 0
for it in range(count):
    w = random_word()
    if w is None:
        print("no word found"); break
    p = (b - T) // 3
    budget, d0, rows = g["study"](w, p, verbose=False)
    done += 1; zero_rows += sum(1 for h, _ in w if h == 0)
    best = min(r[0] for r in rows) + p * a if rows else None
    inb = sum(1 for r in rows if r[0] + p * a <= budget)
    flag = "" if (best is not None and best <= budget) else "   <== OVER"
    if flag:
        bad += 1
    print("%s  budget %d best %s choices %d within %d%s" % (",".join("%d%d" % t for t in w), budget, best, len(rows), inb, flag), flush=True)
print("type (%d,%d), width %d: rings %d (rows with h = 0: %d), rings where no retyped choice is within the budget: %d" % (a, b, T, done, zero_rows, bad))
