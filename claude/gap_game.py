"""Abstract right-jump game for lifts without same-type crossings, tested against true distances at n = 12.

Particles = right-movers in cyclic order, particle i has need nu_i = code mod 3 and gap g_i (left-movers after it).
Free triples of gap can be moved backwards around the ring by hops, so only gamma_i = g_i mod 3 and the number
m of free triples matter.  Moves:

  T (free)  at (i, i+1, i+2): needs gamma_i = gamma_(i+1) = 0 and a left-mover after i+2
            (gamma_(i+2) >= 1, or m >= 1).  nu -= 1 on the three; gamma_(i+2) -= 1; gamma_(i-1) += 1.
  P (cost 2) at (i, i+1): needs gap(i+1) >= 2 (gamma_(i+1) = 2, or m >= 1).  nu += 1 on both;
            gamma_(i+1) -= 2; gamma_(i-1) += 2.
  goal: all nu = 0 and m >= 1.

Whenever a residue wraps, m changes by one.  The game is solved exactly by Dijkstra.

Test: all fully forced lifts at n = 12 (a = b = 6): every right-mover skips h_i >= 1 left-movers directly to
its left, every left-mover is skipped at least once.  For each: e = sum h_i, the game value, and the true waste
W from the distance table.   usage: gap_game.py dist_n12.bin
"""
import heapq
import itertools
import sys

N = 12
A = 6
B = 6
FACT = [1] * 21
for _i in range(1, 21):
    FACT[_i] = FACT[_i - 1] * _i


def rank_of(arr):
    n = len(arr)
    r = 0
    used = 0
    for i in range(n):
        v = arr[i]
        smaller = v - bin(used & ((1 << v) - 1)).count("1")
        r += smaller * FACT[n - 1 - i]
        used |= 1 << v
    return r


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


def game(nu, gam, m0):
    a = len(nu)
    start = (tuple(nu), tuple(gam), m0)
    dist = {start: 0}
    pq = [(0, start)]
    while pq:
        d, st = heapq.heappop(pq)
        if d > dist[st]:
            continue
        nu_, g_, m = st
        if not any(nu_) and m >= 1:
            return d
        for i in range(a):
            j, k, pr = (i + 1) % a, (i + 2) % a, (i - 1) % a
            # T
            if a >= 3 and g_[i] == 0 and g_[j] == 0 and (g_[k] >= 1 or m >= 1):
                n2 = list(nu_); g2 = list(g_); m2 = m
                for q in (i, j, k):
                    n2[q] = (n2[q] - 1) % 3
                if g2[k] == 0:
                    g2[k] = 2; m2 -= 1
                else:
                    g2[k] -= 1
                if pr != k or True:
                    if g2[pr] == 2:
                        g2[pr] = 0; m2 += 1
                    else:
                        g2[pr] += 1
                s2 = (tuple(n2), tuple(g2), min(m2, 3))
                if d < dist.get(s2, 1 << 30):
                    dist[s2] = d; heapq.heappush(pq, (d, s2))
            # P
            if a >= 2 and (g_[j] == 2 or m >= 1):
                n2 = list(nu_); g2 = list(g_); m2 = m
                n2[i] = (n2[i] + 1) % 3; n2[j] = (n2[j] + 1) % 3
                if g2[j] == 2:
                    g2[j] = 0
                else:
                    g2[j] = (g2[j] - 2) % 3; m2 -= 1
                if g2[pr] >= 1:
                    g2[pr] = (g2[pr] + 2) % 3; m2 += 1
                else:
                    g2[pr] = 2
                s2 = (tuple(n2), tuple(g2), min(m2, 3))
                if d + 2 < dist.get(s2, 1 << 30):
                    dist[s2] = d + 2; heapq.heappush(pq, (d + 2, s2))
    return None


def build(word, h):
    """word: string over R/L of length N ending with R; h: holes of the right-movers in order.
    returns arr or None if invalid"""
    n = len(word)
    seq = list(range(n))            # token ids in current order
    typ = list(word)
    rpos = [p for p in range(n) if word[p] == "R"]
    for idx, p in enumerate(rpos):
        cur = seq.index(p)
        for _ in range(h[idx]):
            if cur == 0 or typ[seq[cur - 1]] != "L":
                return None
            seq[cur - 1], seq[cur] = seq[cur], seq[cur - 1]
            cur -= 1
    # seq[q] = token that pi sends to position q, i.e. pi(token) = q
    pi = [0] * n
    for q, tok in enumerate(seq):
        pi[tok] = q
    return [(pi[p] + B) % n for p in range(n)], pi


def main():
    dist = open(sys.argv[1], "rb").read()
    X = N * N // 4
    seen = set()
    stats = {}
    shown = 0
    for Lset in itertools.combinations(range(N - 1), B):
        word = "".join("L" if p in Lset else "R" for p in range(N - 1)) + "R"
        rpos = [p for p in range(N) if word[p] == "R"]
        gaps_before = []
        prev = -1
        for p in rpos:
            gaps_before.append(p - prev - 1); prev = p
        for h in itertools.product(range(1, 4), repeat=A):
            if sum(h) % 2:
                continue
            res = build(word, h)
            if res is None:
                continue
            arr, pi = res
            # every left-mover skipped at least once: pi moves it
            if any(pi[p] == p for p in range(N)):
                continue
            L = lmin(arr)
            e = sum(h)
            if L != A * B - e:
                continue                      # this lift is not minimal
            key = tuple(arr)
            # canonical under rotation of the ring
            best = min(tuple(((arr[(p + r) % N] - r) % N) for p in range(N)) for r in range(N))
            if best in seen:
                continue
            seen.add(best)
            d = dist[rank_of(arr)]
            W = 3 * d - L
            # abstract game: gaps after each particle
            gaps_after = [(rpos[(i + 1) % A] - rpos[i] - 1) % N for i in range(A)]
            nu = [(B - hh) % 3 for hh in h]
            gam = [g % 3 for g in gaps_after]
            m0 = sum(g // 3 for g in gaps_after)
            val = game(nu, gam, m0)
            k = ("game<=e" if (val is not None and val <= e) else "game>e", "W<=e" if W <= e else "W>e")
            stats[k] = stats.get(k, 0) + 1
            if (val is None or val > e) and shown < 12:
                shown += 1
                print("   word %s h=%s e=%d true W=%d game=%s" % (word, h, e, W, val))
    for k in sorted(stats):
        print(k, stats[k])
    print("distinct fully forced elements without same-type crossings, even e:", len(seen))


if __name__ == "__main__":
    main()
