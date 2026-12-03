"""Check exact-distance claims from the Codex notes against exhaustive BFS tables (n <= 12)."""
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
from dist_lookup import D, dist, f, lift_data, rot_sigma

ok = True
print("== rotations: d(rho_b) vs f(ab)")
for n in range(9, 13):
    row = []
    for b in range(1, n):
        arr = rot_sigma(n, b, list(range(n)))
        dd = dist(arr)
        row.append((b, dd, f(b * (n - b))))
    print(n, row)

print("== RESIDUE_CAPACITY (8): dense forward cycle on b+1 consecutive cells, claim d = b(a-1)/3")
for n in range(8, 13):
    for b in range(3, n, 3):
        a = n - b
        if a < 1:
            continue
        for orient in (+1, -1):
            sigma = list(range(n))
            m = b + 1
            for i in range(m):
                sigma[i] = (i + orient) % m
            arr = rot_sigma(n, b, sigma)
            dd = dist(arr)
            _, L, blo, bhi = lift_data(arr)
            claim = b * (a - 1) // 3
            flag = "" if (orient == 1 and dd == claim) or orient == -1 else "   <-- MISMATCH"
            if flag:
                ok = False
            print(f"n={n} b={b} a={a} orient={orient:+d}: d={dd} claim={claim} L={L} f(L)={f(L)} off=[{blo},{bhi}]{flag}")

print("== LOW_SUPPLY_FORWARD: n=2m, 3|m, forward cycle on even cells, claim d=(m^2-m+3)/3")
for m in (3, 6):
    n = 2 * m
    if n < 6:
        continue
    for orient in (+1, -1):
        sigma = list(range(n))
        for i in range(0, n, 2):
            sigma[i] = (i + 2 * orient) % n
        arr = rot_sigma(n, m, sigma)
        if n > 12:
            continue
        if n < 8:
            print(f"m={m} n={n}: table not built for n<8; skip")
            continue
        dd = dist(arr)
        _, L, blo, bhi = lift_data(arr)
        claim = (m * m - m + 3) // 3
        print(f"m={m} n={n} orient={orient:+d}: d={dd} claim={claim} L={L} f(L)={f(L)} off=[{blo},{bhi}]")

print("== single transposition defects of central rotations: max d vs D(n)")
for n in range(9, 13):
    for b in sorted({n // 2, (n + 1) // 2}):
        worst = 0
        for u in range(n):
            for v in range(u + 1, n):
                sigma = list(range(n))
                sigma[u], sigma[v] = v, u
                worst = max(worst, dist(rot_sigma(n, b, sigma)))
        print(f"n={n} b={b}: max d over transposition defects = {worst}, D(n)={D(n)}")
print("ALL OK" if ok else "SOME MISMATCH")
