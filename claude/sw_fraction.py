"""How many elements near the top have a minimal lift whose left-movers all have code 0 (no crossing between two
left-movers), or the mirror property?  Random walk sampling from the half rotation by transpositions that lower L.
usage: sw_fraction.py n samples_per_deficit maxdef seed"""
import itertools, random, sys

def lifts(arr):
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    K = sum(1 for p in range(n) if arr[p] < p)
    out = []
    for S in itertools.combinations(range(n), K):
        S = set(S)
        t = [p + e[p] - (n if p in S else 0) for p in range(n)]
        l = 0
        for i in range(n):
            for j in range(i + 1, n):
                D = t[i] - t[j]
                if D > 0:
                    l += (D - 1) // n + 1
                elif D < 0:
                    l += (-D - 1) // n
        out.append((l, S, t))
    m = min(o[0] for o in out)
    return m, [o for o in out if o[0] == m]

def props(t, S):
    n = len(t)
    def T(q):
        return t[q % n] + n * (q // n)
    noLL = all(not any(T(q) < t[p] for q in range(p + 1, p + 3 * n)) for p in S)
    R = [p for p in range(n) if p not in S]
    noRR = all(not any(T(q) > t[p] for q in range(p - 3 * n, p)) for p in R)
    return noLL, noRR

def main():
    n, per, maxdef, seed = [int(v) for v in sys.argv[1:5]]
    rng = random.Random(seed)
    b = n // 2; X = n * n // 4
    for E in range(1, maxdef + 1):
        cnt = [0, 0, 0, 0]; got = 0; tries = 0
        while got < per and tries < per * 400:
            tries += 1
            arr = [(p + b) % n for p in range(n)]
            ok = True
            for step in range(E):
                # random transposition of two targets lowering L by exactly 1
                for _ in range(200):
                    i, j = rng.sample(range(n), 2)
                    a2 = list(arr); a2[i], a2[j] = a2[j], a2[i]
                    m2, _l = lifts(a2)
                    if m2 == X - step - 1:
                        arr = a2; break
                else:
                    ok = False; break
            if not ok:
                continue
            got += 1
            m, ls = lifts(arr)
            anyLL = anyRR = False
            for l, S, t in ls:
                a1, a2_ = props(t, S)
                anyLL |= a1; anyRR |= a2_
            cnt[0] += 1
            cnt[1] += anyLL
            cnt[2] += anyRR
            cnt[3] += (anyLL or anyRR)
        print("n=%d deficit %d: sampled %d; some minimal lift without L-L crossings: %d; without R-R crossings: %d; either: %d" % (n, E, cnt[0], cnt[1], cnt[2], cnt[3]), flush=True)

main()
