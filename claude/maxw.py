"""Largest waste W = 3d - L by deficit E from the hist2 tables (every permutation, own minimal length).  usage: maxw.py file"""
import sys
n = None; best = {}
for line in open(sys.argv[1], encoding="utf-8"):
    if line.startswith("#"):
        if "n=" in line and n is None:
            n = int(line.split("n=")[1].split()[0])
        continue
    p = list(map(int, line.split())); b, e, d, c = p[:4]
    a = n - b; L = a * b - e; X = n * n // 4; E = X - L; Wst = 3 * d - L
    t = best.setdefault(E, {})
    t[Wst] = t.get(Wst, 0) + c
X = n * n // 4
print("n=%d X=%d: for each deficit E the largest waste W (and how the budget E+delta compares)" % (n, X))
line = []
for E in sorted(best):
    L = X - E; delta = {0: 3, 1: 2, 2: 4}[X % 3]
    line.append("E=%d:W<=%d(bud %d)" % (E, max(best[E]), E + delta))
for i in range(0, len(line), 8):
    print("  " + "  ".join(line[i:i + 8]))
print("overall largest W:", max(max(t) for t in best.values()))
