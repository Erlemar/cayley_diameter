"""Upper bounds on the waste of dense families at sizes beyond 32, with mono_lift.exe.

Candidate lifts: the canonical minimal lift with all cyclic tie-breaks, and the lifts obtained from it by retyping
one or two pairs (one right-mover becomes a left-mover and one left-mover becomes a right-mover).  For
T = f(L), f(L) + 2, ... the script searches a monotone word of T moves in these lifts.  The value reported is an
upper bound for d (it is exact only when a smaller T is excluded by another argument).

usage: dense_w.py family nmin nmax step [maxnodes] [maxflip]
   family: alt (pattern 1,0), s102 (pattern 1,0,2), s1023 (1,0,2,3), stair (evens +2, odds -2), s3120 (3,1,2,0,4,5)
"""
import itertools
import subprocess
import sys

EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/mono_lift.exe"


def afflen(t, n):
    l = 0
    for i in range(n):
        ti = t[i]
        for j in range(i + 1, n):
            D = ti - t[j]
            if D > 0:
                l += (D - 1) // n + 1
            elif D < 0:
                l += (-D - 1) // n
    return l


def family(name, n):
    b = n // 2
    if name == "alt":
        pi = [p ^ 1 for p in range(n)]
    elif name == "stair":
        pi = [(p + 2) % n if p % 2 == 0 else (p - 2) % n for p in range(n)]
    else:
        pat = {"s102": [1, 0, 2], "s1023": [1, 0, 2, 3], "s3120": [3, 1, 2, 0, 4, 5], "s1302": [1, 3, 0, 2]}[name]
        m = len(pat)
        if n % m:
            return None
        pi = [pat[p % m] + (p // m) * m for p in range(n)]
    return [(pi[p] + b) % n for p in range(n)]


def lifts_for(arr, maxflip):
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    K = sum(1 for p in range(n) if arr[p] < p)
    out = {}
    order0 = sorted(range(n), key=lambda p: -e[p])
    estar = e[order0[K - 1]] if K > 0 else None
    must = [p for p in range(n) if K > 0 and e[p] > estar]
    tied = [p for p in range(n) if K > 0 and e[p] == estar]
    need = K - len(must)
    base_sets = []
    for o in range(n):
        tt = sorted(tied, key=lambda p: (p - o) % n)
        base_sets.append(frozenset(must + tt[:need]))
    for ls in set(base_sets):
        t = [p + e[p] - (n if p in ls else 0) for p in range(n)]
        out[ls] = afflen(t, n)
    Lmin = min(out.values())
    mins = [ls for ls, l in out.items() if l == Lmin]
    if maxflip >= 1:
        for ls in mins[:3]:
            R = [p for p in range(n) if p not in ls]
            Lm = sorted(ls)
            for i in R:
                for j in Lm:
                    ns = frozenset((ls - {j}) | {i})
                    if ns in out:
                        continue
                    t = [p + e[p] - (n if p in ns else 0) for p in range(n)]
                    out[ns] = afflen(t, n)
    return Lmin, sorted(out.items(), key=lambda kv: kv[1])


def main():
    fam, nmin, nmax, step = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    maxnodes = int(sys.argv[5]) if len(sys.argv) > 5 else 2000000
    maxflip = int(sys.argv[6]) if len(sys.argv) > 6 else 1
    for n in range(nmin, nmax + 1, step):
        arr = family(fam, n)
        if arr is None:
            continue
        L, lifts = lifts_for(arr, maxflip)
        X = n * n // 4
        E = X - L
        f = (L + 2 * (L % 3)) // 3
        D = (X + 4) // 3
        res = "none up to D"
        T = f
        while T <= D:
            cand = [ls for ls, l in lifts if l <= 3 * T and (3 * T - l) % 2 == 0][:400]
            masks = ",".join("%x" % sum(1 << p for p in ls) for ls in cand)
            if cand:
                out = subprocess.run([EXE, str(n), str(T), ",".join(map(str, arr)), str(maxnodes), masks],
                                     capture_output=True, text=True).stdout
                if "FOUND" in out:
                    info = out.splitlines()[0]
                    res = "T=%d W<=%d (%s)" % (T, 3 * T - L, info.split("moves, ")[1])
                    break
                if "LIMIT" in out:
                    res = "LIMIT at T=%d" % T
                    # keep going: a longer word may be easy
            T += 2
        print("%s n=%d L=%d E=%d Wmin=%d D=%d lifts=%d : %s" % (fam, n, L, E, 2 * (L % 3), D, len(lifts), res), flush=True)


if __name__ == "__main__":
    main()
