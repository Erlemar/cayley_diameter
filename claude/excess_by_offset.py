"""Max excess k = (W - Wmin)/6 by offset b and bumps e, from a hist2 file.  usage: excess_by_offset.py hist2_nN.txt"""
import sys
path = sys.argv[1]
n = None
rows = []
for line in open(path, encoding="utf-8"):
    if line.startswith("#"):
        if "n=" in line and n is None:
            n = int(line.split("n=")[1].split()[0])
        continue
    p = list(map(int, line.split()))
    rows.append(p[:4])
X = n * n // 4
tab = {}
for b, e, d, c in rows:
    a = n - b
    L = a * b - e
    W = 3 * d - L
    k = (W - 2 * (L % 3)) // 6
    t = tab.setdefault(b, {}).setdefault(e, {})
    t[k] = t.get(k, 0) + c
print("n=%d X=%d; per offset b (a = n - b): for each bump count e the counts by excess k" % (n, X))
for b in sorted(tab):
    a = n - b
    print("offset b=%d a=%d  ab=%d  E0=%d" % (b, a, a * b, X - a * b))
    line = []
    for e in sorted(tab[b]):
        t = tab[b][e]
        kmax = max(t)
        line.append("e=%d:kmax=%d(%d)" % (e, kmax, t[kmax]))
    print("   " + " ".join(line))
