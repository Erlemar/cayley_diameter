"""Static test: for random elements near the top at n = 12, the least length of a binary lift that is directly
sweepable (all codes divisible by 3 and three cyclically consecutive zero codes, or the mirror statement for
dual codes), compared with 3 d(x).   usage: static_lift.py dist_n12.bin samples_per_deficit maxdef seed"""
import itertools, random, sys
N = 12
FACT = [1] * 21
for _i in range(1, 21):
    FACT[_i] = FACT[_i - 1] * _i

def rank_of(arr):
    r = 0; used = 0
    for i in range(N):
        v = arr[i]
        r += (v - bin(used & ((1 << v) - 1)).count("1")) * FACT[N - 1 - i]
        used |= 1 << v
    return r

def all_lifts(arr):
    n = N
    e = [(arr[p] - p) % n for p in range(n)]
    K = sum(1 for p in range(n) if arr[p] < p)
    for S in itertools.combinations(range(n), K):
        Sset = set(S)
        yield [p + e[p] - (n if p in Sset else 0) for p in range(n)]

def codes(t):
    n = N
    ext = [t[q % n] + n * (q // n) for q in range(-3 * n, 4 * n)]
    c = [0] * n; cd = [0] * n
    for p in range(n):
        tp = t[p]
        c[p] = sum(1 for q in range(p + 1, p + 3 * n) if ext[q + 3 * n] < tp)
        cd[p] = sum(1 for q in range(p - 3 * n, p) if ext[q + 3 * n] > tp)
    return c, cd

def packet(c):
    n = N
    return any(c[p] == 0 and c[(p + 1) % n] == 0 and c[(p + 2) % n] == 0 for p in range(n))

def main():
    dist = open(sys.argv[1], "rb").read()
    per, maxdef, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rng = random.Random(seed)
    b = N // 2; X = N * N // 4
    for E in range(0, maxdef + 1):
        tab = {}; got = 0
        while got < per:
            arr = [(p + b) % N for p in range(N)]
            ok = True
            for step in range(E):
                for _ in range(300):
                    i, j = rng.sample(range(N), 2)
                    a2 = list(arr); a2[i], a2[j] = a2[j], a2[i]
                    best = min(sum(codes(t)[0]) for t in all_lifts(a2)) if False else None
                    # cheap L via minimal lift rule
                    e = [(a2[p] - p) % N for p in range(N)]
                    k = sum(1 for p in range(N) if a2[p] < p)
                    idx = sorted(range(N), key=lambda p: -e[p])
                    dd = [0] * N
                    for r_, p in enumerate(idx):
                        dd[p] = e[p] - N if r_ < k else e[p]
                    L = 0
                    for x in range(N):
                        tx = x + dd[x]
                        for y in range(x + 1, N):
                            ty = y + dd[y]
                            L += (ty < tx) + (ty - N > tx)
                    if L == X - step - 1:
                        arr = a2; break
                else:
                    ok = False; break
            if not ok:
                continue
            got += 1
            d = dist[rank_of(arr)]
            best = None
            for t in all_lifts(arr):
                c, cd = codes(t)
                l = sum(c)
                if best is not None and l >= best:
                    continue
                if (all(v % 3 == 0 for v in c) and packet(c)) or (all(v % 3 == 0 for v in cd) and packet(cd)):
                    best = l
            key = "no sweepable binary lift" if best is None else ("static = 3d" if best == 3 * d else "static - 3d = %d" % (best - 3 * d))
            tab[key] = tab.get(key, 0) + 1
        print("deficit %d:" % E, dict(sorted(tab.items())), flush=True)

main()
