"""Periodic dense families x = rho_b * pi, pi = a block pattern repeated around the circle.
For each (pattern, n, b): L, E, f(L), D, and the least T (from f(L), step 2) for which mono_one finds a
monotone word.  Usage: dense_families.py nmin nmax maxnodes [pattern ...]   (pattern like 1,0 or 1,0,2)"""
import subprocess, sys
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/mono_one.exe"

def lmin(arr):
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    k = sum(1 for p in range(n) if arr[p] < p)
    idx = sorted(range(n), key=lambda p: -e[p])
    d = [0] * n
    for r, p in enumerate(idx):
        d[p] = e[p] - n if r < k else e[p]
    L = 0
    for i in range(n):
        ti = i + d[i]
        for j in range(i + 1, n):
            tj = j + d[j]
            L += (tj < ti) + (tj - n > ti)
    return L

def run(n, T, arr, maxnodes, nf=0):
    out = subprocess.run([EXE, str(n), str(T), ",".join(map(str, arr)), str(maxnodes), "1000000", str(nf)],
                         capture_output=True, text=True).stdout
    if "FOUND" in out:
        return 1, out
    if "LIMIT" in out:
        return -1, out
    return 0, out

def main():
    nmin, nmax, maxnodes = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    pats = [[int(v) for v in s.split(",")] for s in sys.argv[4:]] or [[1, 0], [1, 0, 2], [2, 1, 0], [1, 2, 0, 5, 3, 4]]
    for pat in pats:
        m = len(pat)
        for n in range(nmin, nmax + 1):
            if n % m:
                continue
            pi = [pat[p % m] + (p // m) * m for p in range(n)]
            for b in sorted(set([n // 2, (n + 1) // 2])):
                arr = [(pi[p] + b) % n for p in range(n)]
                L = lmin(arr); X = n * n // 4; E = X - L; D = (X + 4) // 3
                f = (L + 2 * (L % 3)) // 3
                delta = [3, 2, 4][X % 3]
                res = "none<=D+2"
                T = f
                while T <= D + 2:
                    r, out = run(n, T, arr, maxnodes)
                    if r == 1:
                        res = "T=%d W=%d slack=%d" % (T, 3 * T - L, E + delta - (3 * T - L)); break
                    if r == -1:
                        res = "LIMIT at T=%d" % T; break
                    T += 2
                print("pat=%s n=%d b=%d L=%d E=%d f=%d D=%d  %s" % (",".join(map(str, pat)), n, b, L, E, f, D, res), flush=True)

main()
