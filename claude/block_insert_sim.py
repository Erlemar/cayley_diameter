"""Block insertion lemma: constructive simulation, checked on exact distance tables.

Small ring S_m, word v (a geodesic for y1 from the distance table).  Insert a block F of three adjacent tokens with
adjacent targets (start gap p, target gap q).  The word v fixes a lift of y1; with it every small token z has a
need: +1 (z has to pass F to the right), -1 (to the left) or 0.  The big word is built move by move:

  window without F inside            : the same move
  window with F inside, the mover has to cross F
                                     : two moves of the mover over the six tokens (three old ones and F)
  window with F inside, otherwise    : F leaves the window on the far side: every window token beyond F jumps
                                       over F (one move each, each must be a needed crossing), then the old move
  at the end                         : the remaining needed crossings, one move each

Obstruction: a token beyond F that must not cross F (F is sandwiched).  Without obstruction the big word has
len(v) + c moves, c = number of needed crossings.  The script verifies the big word on the big ring and compares
with the exact distance.     usage: block_insert_sim.py m samples seed [near_top_transpositions] [tries]
"""
import random
import sys

import numpy as np

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg

S = "C:/Users/USER/AppData/Local/Temp/claude/57128b995081d49a/c7389faa-7fb5-4512-99e4-b7ad0a2cdb55/scratchpad"


def apply_move(arr, s, kind):
    n = len(arr)
    i0, i1, i2, i3 = s % n, (s + 1) % n, (s + 2) % n, (s + 3) % n
    v0, v1, v2, v3 = arr[i0], arr[i1], arr[i2], arr[i3]
    if kind == "J":
        arr[i0], arr[i1], arr[i2], arr[i3] = v1, v2, v3, v0
    else:
        arr[i0], arr[i1], arr[i2], arr[i3] = v3, v0, v1, v2


def geodesic(arr, dist, rng):
    """random geodesic from arr to the identity: list of (s, kind)"""
    m = len(arr)
    cur = list(arr)
    d = int(dist[gg.rank_of(cur)])
    word = []
    while d > 0:
        cands = []
        for s in range(m):
            for kind in ("J", "K"):
                nxt = list(cur)
                apply_move(nxt, s, kind)
                if int(dist[gg.rank_of(nxt)]) == d - 1:
                    cands.append((s, kind, nxt))
        s, kind, nxt = rng.choice(cands)
        word.append((s, kind))
        cur = nxt
        d -= 1
    return word


def lift_of_word(arr, word):
    """lifted final positions of the tokens, indexed by start position"""
    m = len(arr)
    where = list(range(m))            # where[start] = current lifted position
    at = list(range(m))               # at[pos mod m] = start index of the token there
    for s, kind in word:
        idx = [(s + i) % m for i in range(4)]
        toks = [at[i] for i in idx]
        if kind == "J":
            where[toks[0]] += 3
            for t in toks[1:]:
                where[t] -= 1
            at[idx[0]], at[idx[1]], at[idx[2]], at[idx[3]] = toks[1], toks[2], toks[3], toks[0]
        else:
            where[toks[3]] -= 3
            for t in toks[:3]:
                where[t] += 1
            at[idx[0]], at[idx[1]], at[idx[2]], at[idx[3]] = toks[3], toks[0], toks[1], toks[2]
    return where


def needs_of(arr, word, p, q):
    m = len(arr)
    T = lift_of_word(arr, word)
    need = [0] * m                    # indexed by start position of the small token
    for s0 in range(m):
        cnt = 0
        for j in range(-3, 4):
            left0 = s0 < p + m * j
            left1 = T[s0] < q + m * j
            if left0 != left1:
                cnt += 1 if left0 else -1
        need[s0] = cnt
    return need


def simulate(arr, word, p, q):
    """returns (status, big word, c).  status: ok, obstructed or stuck"""
    m = len(arr)
    need = needs_of(arr, word, p, q)
    c = sum(abs(v) for v in need)
    at = list(range(m))               # small arrangement: at[pos] = start index of the token
    st = {"g": p}                     # gap index of the copy F_0 in the small cover

    def B(sig):
        return sig + 3 * ((sig - st["g"]) // m + 1)

    big = []

    def inside(s):
        """gap index of a copy of F strictly inside the window s..s+3, or None"""
        for gam in (s + 1, s + 2, s + 3):
            if (gam - st["g"]) % m == 0:
                return gam
        return None

    for s, kind in word:
        gam = inside(s)
        toks = [at[(s + i) % m] for i in range(4)]
        if gam is not None:
            gi = gam - s
            s = s - (gam - st["g"])     # move the window to the copy of the cover in which F_0 is the block inside
            if kind == "J":
                if need[toks[0]] > 0:
                    b0 = B(s)
                    big.append((b0, "J"))
                    big.append((b0 + 3, "J"))
                    need[toks[0]] -= 1
                    st["g"] -= 1
                else:
                    for j in range(gi, 4):
                        if need[toks[j]] >= 0:
                            return "obstructed", None, c
                        big.append((B(st["g"] - 1) + 1, "K"))
                        need[toks[j]] += 1
                        st["g"] += 1
                    big.append((B(s), "J"))
            else:
                if need[toks[3]] < 0:
                    b0 = B(s)
                    big.append((b0 + 3, "K"))
                    big.append((b0, "K"))
                    need[toks[3]] += 1
                    st["g"] += 1
                else:
                    for j in range(gi - 1, -1, -1):
                        if need[toks[j]] <= 0:
                            return "obstructed", None, c
                        big.append((B(st["g"] - 1), "J"))
                        need[toks[j]] -= 1
                        st["g"] -= 1
                    big.append((B(s), "K"))
        else:
            big.append((B(s), kind))
        if kind == "J":
            for i in range(3):
                at[(s + i) % m] = toks[i + 1]
            at[(s + 3) % m] = toks[0]
        else:
            at[s % m] = toks[3]
            for i in range(3):
                at[(s + i + 1) % m] = toks[i]
    guard = 0
    while any(need):
        guard += 1
        if guard > 10 * m:
            return "stuck", None, c
        lt = at[(st["g"] - 1) % m]
        rt = at[st["g"] % m]
        if need[lt] > 0:
            big.append((B(st["g"] - 1), "J"))
            need[lt] -= 1
            st["g"] -= 1
        elif need[rt] < 0:
            big.append((B(st["g"] - 1) + 1, "K"))
            need[rt] += 1
            st["g"] += 1
        else:
            return "stuck", None, c
    return "ok", big, c


def insert_block(arr, p, q):
    m = len(arr)
    y = []
    for pos in range(m + 1):
        if pos == p:
            y.extend([q, q + 1, q + 2])
        if pos < m:
            tv = arr[pos]
            y.append(tv + 3 if tv >= q else tv)
    return y


def main():
    m, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    near = int(sys.argv[4]) if len(sys.argv) > 4 else -1
    tries = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    n = m + 3
    dm = np.memmap("%s/dist_n%d.bin" % (S, m), dtype=np.uint8, mode="r")
    dn = np.memmap("%s/dist_n%d.bin" % (S, n), dtype=np.uint8, mode="r")
    rng = random.Random(seed)
    stats = {"ok": 0, "obstructed": 0, "stuck": 0, "bad": 0}
    slack = {}
    for _ in range(samples):
        if near >= 0:
            b = m // 2
            pi = list(range(m))
            for _k in range(near):
                i, j = rng.sample(range(m), 2)
                pi[i], pi[j] = pi[j], pi[i]
            arr = [(pi[x] + b) % m for x in range(m)]
        else:
            arr = list(range(m))
            rng.shuffle(arr)
        p = rng.randrange(m + 1)
        q = rng.randrange(m + 1)
        y = insert_block(arr, p, q)
        d2 = int(dn[gg.rank_of(y)])
        best = None
        status = None
        for _t in range(tries):
            word = geodesic(arr, dm, rng)
            status, big, c = simulate(arr, word, p, q)
            if status == "ok":
                chk = list(y)
                for s, kind in big:
                    apply_move(chk, s, kind)
                if chk != list(range(n)) or len(big) != len(word) + c:
                    status = "bad"
                    break
                if best is None or len(big) < best:
                    best = len(big)
        if best is not None:
            stats["ok"] += 1
            k = best - d2
            slack[k] = slack.get(k, 0) + 1
        else:
            stats[status] += 1
    print("m=%d -> n=%d near=%d tries=%d: %s" % (m, n, near, tries, stats))
    print("   (constructed length) - d(y):", dict(sorted(slack.items())))


if __name__ == "__main__":
    main()
