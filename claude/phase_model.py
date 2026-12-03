"""Pure phase model of a tight ring: right-mover k must gain phase r_k = (b - h_k) mod 3.
P on two consecutive right-movers: +2 each, cost 1.  V on three consecutive right-movers with equal current
phases (both bonds 0 mod 3): +1 each, free.  minP = least number of P.  Compare 2*minP with the exact waste.
usage: phase_model.py a b count seed"""
import sys, random, collections
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)


def min_p(w, allow_v=True):
    a = len(w); b = sum(g for h, g in w)
    # position order left to right: k = a-1 .. 0 ; index i = position order
    hs = [w[k][0] for k in range(a - 1, -1, -1)]
    gs = [w[k][1] for k in range(a - 1, -1, -1)]      # gs[i] = left-movers right of particle i (before particle i+1)
    need = tuple((b - h) % 3 for h in hs)
    d0 = [g % 3 for g in gs]                           # bond i between particle i and i+1 (cyclic)
    start = tuple([0] * a)
    dist = {start: 0}; dq = collections.deque([start])
    while dq:
        s = dq.popleft(); ds = dist[s]
        if s == need:
            return ds
        bond = [(d0[i] + s[(i + 1) % a] - s[i]) % 3 for i in range(a)]
        if allow_v:
            for i in range(a):
                if bond[i] == 0 and bond[(i + 1) % a] == 0 and a >= 3:
                    t = list(s)
                    for j in (i, (i + 1) % a, (i + 2) % a):
                        t[j] = (t[j] + 1) % 3
                    t = tuple(t)
                    if t not in dist or dist[t] > ds:
                        dist[t] = ds; dq.appendleft(t)
        for i in range(a):
            t = list(s)
            for j in (i, (i + 1) % a):
                t[j] = (t[j] + 2) % 3
            t = tuple(t)
            if t not in dist:
                dist[t] = ds + 1; dq.append(t)
    return None


def main():
    a, b, count, seed = (int(x) for x in sys.argv[1:5])
    rng = random.Random(seed); tab = {}
    for it in range(count):
        w = ns["random_ring"](a, b, rng); arr = ns["build"](w); e = sum(h for h, g in w)
        L, d = ns["exact"](arr, 100000000)
        if d is None:
            continue
        Wst = 3 * d - L; mp = min_p(w); mp0 = min_p(w, False)
        key = (Wst, 2 * mp, 2 * mp0 if mp0 is not None else -1)
        tab.setdefault(key, []).append((e, w))
    print("a=%d b=%d: (exact W, 2*minP with V, 2*minP without V): count, e range" % (a, b))
    for key in sorted(tab):
        es = [e for e, w in tab[key]]
        print("  W=%2d  phase %2d  right-only %2d : %3d   e %d..%d   e.g. %s" % (key[0], key[1], key[2], len(es), min(es), max(es), "".join("%d%d " % (h, g) for h, g in tab[key][0][1])))


main()
