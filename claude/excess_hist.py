"""Distribution of the excess waste (W - Wmin)/6 by deficit E, from a hist2 file (offset b, bumps e, distance d, count).
usage: excess_hist.py hist2_nN.txt [Emax]"""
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
Emax = int(sys.argv[2]) if len(sys.argv) > 2 else X
tab = {}
for b, e, d, c in rows:
    a = n - b
    L = a * b - e
    E = X - L
    Wm = 2 * (L % 3)
    W = 3 * d - L
    k = (W - Wm) // 6
    assert (W - Wm) % 6 == 0 and k >= 0, (b, e, d)
    tab.setdefault(E, {})
    tab[E][k] = tab[E].get(k, 0) + c
print("n=%d X=%d   E : counts by excess k = (W - Wmin)/6" % (n, X))
for E in sorted(tab):
    if E > Emax:
        break
    t = tab[E]
    print("E=%3d Wmin=%d  " % (E, 2 * ((X - E) % 3)) + "  ".join("k=%d:%d" % (k, t[k]) for k in sorted(t)))
