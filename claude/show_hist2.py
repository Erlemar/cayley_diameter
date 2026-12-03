"""Summaries of the (b, e, d) histogram written by bfs2.

usage: show_hist2.py hist2_nN.txt [detail_b_list] [emax]
"""
import sys

path = sys.argv[1]
H = {}
n = None
for line in open(path, encoding="utf-8"):
    if line.startswith("#"):
        if "n=" in line and n is None:
            n = int(line.split("n=")[1].split()[0])
        print(line.strip()[:300])
        continue
    parts = list(map(int, line.split()))
    b, e, d, c = parts[:4]
    ex = parts[4] if len(parts) > 4 else -1
    H.setdefault(b, {}).setdefault(e, {})[d] = (c, ex)


def f(L):
    return (L + 2 * (L % 3)) // 3


def delta(m):
    return (3, 2, 4)[m % 3]


X = n * n // 4
Dn = (X + 4) // 3
print(f"n={n} X={X} D={Dn}")
print("  b   a   ab  delta(ab)  count        maxd  max(3d-ab)  ok(F)  diam-slack  first e with k>=1 / k>=2 / k>=3")
for b in sorted(H):
    a = n - b
    ab = a * b
    cnt = sum(c for e in H[b] for (c, _) in H[b][e].values())
    maxd = max(d for e in H[b] for d in H[b][e])
    exc = max(3 * d - ab for e in H[b] for d in H[b][e])
    firsts = {}
    for e in sorted(H[b]):
        L = ab - e
        wmin = 2 * (L % 3)
        for d in H[b][e]:
            k = (3 * d - L - wmin) // 6
            for kk in (1, 2, 3):
                if k >= kk and kk not in firsts:
                    firsts[kk] = e
    print(f"{b:3d} {a:3d} {ab:4d} {delta(ab):6d} {cnt:14d} {maxd:6d} {exc:8d}   {'ok' if exc <= delta(ab) else 'NO':4s} {3*Dn-ab-exc:6d}      "
          f"{firsts.get(1, '-')} / {firsts.get(2, '-')} / {firsts.get(3, '-')}")

if len(sys.argv) > 2:
    bsel = [int(v) for v in sys.argv[2].split(",")]
    emax = int(sys.argv[3]) if len(sys.argv) > 3 else 30
    for b in bsel:
        a = n - b
        ab = a * b
        print(f"--- n={n} b={b} a={a} ab={ab} delta={delta(ab)}  (budget for Conj F: W <= e + delta)")
        for e in range(0, emax + 1):
            if e not in H[b]:
                continue
            L = ab - e
            wmin = 2 * (L % 3)
            row = H[b][e]
            s = " ".join(f"k{(3*d-L-wmin)//6}:{c}" for d, (c, _) in sorted(row.items()))
            kmax = max((3 * d - L - wmin) // 6 for d in row)
            allowed = (e + delta(ab) - wmin) // 6
            tag = "TIGHT" if kmax == allowed else ("VIOL" if kmax > allowed else "")
            print(f"  e={e:2d} L={L:3d} Wmin={wmin} kmax={kmax} allowed={allowed} {tag:5s} | {s}")
