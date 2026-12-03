"""Scan of dense periodic families: x = rho_(n/2) * (block pattern repeated), all patterns of S_m.

For every pattern (up to reversal and inverse) and every size n in the list, search a monotone word of at most
D(n) moves with mono_lift.exe in the canonical minimal lifts and the lifts with one retyped pair.
A pattern for which nothing is found is only a CANDIDATE: the monotone search is an upper bound tool.

usage: periodic_scan.py m "n1,n2,..." [maxnodes=2000000] [maxflip=1] [workers=6] [only_derangements=0]
"""
import itertools
import subprocess
import sys
from multiprocessing import Pool

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import dense_w

EXE = dense_w.EXE


def canon(pat):
    m = len(pat)
    inv = [0] * m
    for i, v in enumerate(pat):
        inv[v] = i
    rev = lambda q: tuple(m - 1 - q[m - 1 - i] for i in range(m))
    return min(tuple(pat), tuple(inv), rev(pat), rev(inv))


def job(args):
    pat, n, maxnodes, maxflip = args
    m = len(pat)
    b = n // 2
    pi = [pat[p % m] + (p // m) * m for p in range(n)]
    arr = [(pi[p] + b) % n for p in range(n)]
    L, lifts = dense_w.lifts_for(arr, maxflip)
    X = n * n // 4
    E = X - L
    f = (L + 2 * (L % 3)) // 3
    D = (X + 4) // 3
    res = "NONE up to D"
    T = f
    status = "none"
    while T <= D:
        cand = [ls for ls, l in lifts if l <= 3 * T and (3 * T - l) % 2 == 0][:400]
        masks = ",".join("%x" % sum(1 << p for p in ls) for ls in cand)
        if cand:
            out = subprocess.run([EXE, str(n), str(T), ",".join(map(str, arr)), str(maxnodes), masks],
                                 capture_output=True, text=True).stdout
            if "FOUND" in out:
                info = out.splitlines()[0]
                res = "T=%d W=%d k=%d (%s)" % (T, 3 * T - L, (3 * T - L - 2 * (L % 3)) // 6, info.split("moves, ")[1])
                status = "found"
                break
            if "LIMIT" in out:
                status = "limit"
        T += 2
    if status == "limit":
        res = "LIMIT (no word found up to D)"
    return "pat=%s n=%d L=%d E=%d Wmin=%d D=%d lifts=%d : %s" % (",".join(map(str, pat)), n, L, E, 2 * (L % 3), D, len(lifts), res)


def main():
    m = int(sys.argv[1])
    ns = [int(v) for v in sys.argv[2].split(",")]
    maxnodes = int(sys.argv[3]) if len(sys.argv) > 3 else 2000000
    maxflip = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 6
    onlyder = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    pats = sorted(set(canon(p) for p in itertools.permutations(range(m))))
    if onlyder:
        pats = [p for p in pats if all(p[i] != i for i in range(m))]
    jobs = [(p, n, maxnodes, maxflip) for n in ns for p in pats if n % m == 0 and (n // 2) % 1 == 0]
    print("patterns %d, jobs %d" % (len(pats), len(jobs)), flush=True)
    with Pool(workers) as pool:
        for line in pool.imap_unordered(job, jobs, chunksize=1):
            print(line, flush=True)


if __name__ == "__main__":
    main()
