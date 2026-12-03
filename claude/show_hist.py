import sys
n = int(sys.argv[1]); bsel = [int(v) for v in sys.argv[2].split(",")]; emax = int(sys.argv[3])
H = {}
for line in open(sys.argv[4], encoding="utf-8"):
    b, e, d, c = map(int, line.split())
    H.setdefault((b, e), {})[d] = c
def f(L):
    return (L + 2 * (L % 3)) // 3
for b in bsel:
    a = n - b
    print(f"n={n} b={b} a={a} ab={a*b}")
    for e in range(0, emax + 1):
        if (b, e) not in H: continue
        L = a * b - e
        row = H[(b, e)]
        wmin = 2 * (L % 3)
        s = " ".join(f"W{3*d-L - wmin:+d}:{c}" for d, c in sorted(row.items()))
        print(f"  e={e:2d} L={L:3d} f={f(L):2d} Wmin={wmin}  excess-waste hist: {s}")
