"""Test of the commuting-swap law beyond BFS range.

Law (true for every instance with n <= 12, min(a,b) >= 4, 3 | ab):
    x = rho_b * prod_{p in P} (p, p+1),  P a set of pairwise non-adjacent cuts   ==>   d(x) = ab/3 + (|P| mod 2).

For each instance the exact solver is run at T = pred - 2 (must be EXHAUSTED) and at T = pred (must be FOUND).
usage: swap_law.py "n:b,n:b,..." samples_per_q maxnodes seed [qmax]
"""
import random
import subprocess
import sys

EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/tight2d.exe"


def run(n, T, perm, maxnodes):
    out = subprocess.run([EXE, "one", str(n), str(T), ",".join(map(str, perm)), str(maxnodes)],
                         capture_output=True, text=True, encoding="utf-8").stdout
    if "FOUND" in out:
        res = "FOUND"
    elif "EXHAUSTED" in out:
        res = "EXHAUSTED"
    elif "NODE LIMIT" in out:
        res = "LIMIT"
    else:
        res = "ERROR"
    nodes = 0
    for line in out.splitlines():
        if line.startswith("nodes="):
            nodes = int(line.split()[0].split("=")[1])
    return res, nodes


def random_indep(n, q, rnd):
    for _ in range(10000):
        P = sorted(rnd.sample(range(n), q))
        if all((P[(i + 1) % q] - P[i]) % n >= 2 for i in range(q)) or q == 1:
            return P
    return None


def main():
    grids = [tuple(map(int, g.split(":"))) for g in sys.argv[1].split(",")]
    samples = int(sys.argv[2]); maxnodes = int(sys.argv[3]); rnd = random.Random(int(sys.argv[4]))
    qmax = int(sys.argv[5]) if len(sys.argv) > 5 else 6
    for (n, b) in grids:
        a = n - b; ab = a * b
        assert ab % 3 == 0
        stats = {}
        for q in range(1, qmax + 1):
            seen = set()
            for _ in range(samples):
                P = random_indep(n, q, rnd)
                if P is None or tuple(P) in seen:
                    continue
                seen.add(tuple(P))
                sig = list(range(n))
                for p in P:
                    r = (p + 1) % n
                    sig[p], sig[r] = sig[r], sig[p]
                x = [(sig[p] + b) % n for p in range(n)]
                pred = ab // 3 + (q % 2)
                lo, n1 = run(n, pred - 2, x, maxnodes)
                hi, n2 = run(n, pred, x, maxnodes)
                key = (lo, hi)
                stats.setdefault(q, {}).setdefault(key, 0)
                stats[q][key] += 1
                if key != ("EXHAUSTED", "FOUND"):
                    print("  n=%d b=%d q=%d P=%s pred=%d below=%s at=%s nodes=%d,%d" % (n, b, q, P, pred, lo, hi, n1, n2), flush=True)
        for q in sorted(stats):
            print("n=%d b=%d ab=%d q=%d pred=%d : %s" % (n, b, ab, q, ab // 3 + (q % 2), stats[q]), flush=True)


if __name__ == "__main__":
    main()
