"""Thin remainder after laps of RIGHT jumps (mirror of thin_remainder.py): on the pattern of a tight ring every
right-mover passes its t - h nearest left-movers on the right (t = b mod 3; t = 4: codes 3 and 2).
Exact distance against floor((t a + 4)/3).   usage: thin_h.py a b t count seed [all=0] [maxnodes]"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)


def remainder_h(w, t):
    a = len(w); b = sum(g for h, g in w); n = a + b
    seq = []; hs = []
    for k in range(a - 1, -1, -1):
        seq.append("R"); hs.append(w[k][0]); seq.extend(["L"] * w[k][1])
    rpos = [p for p in range(n) if seq[p] == "R"]
    disp = [0] * n
    for m in range(a):
        code = t - hs[m]
        if code < 0:
            return None
        q = rpos[m]; cnt = 0
        while cnt < code:
            q = (q + 1) % n
            if seq[q] == "L":
                disp[q] -= 1; cnt += 1
        disp[rpos[m]] = code
    arr = [(p + disp[p]) % n for p in range(n)]
    if sorted(arr) != list(range(n)):
        return None
    return arr, sum(d for d in disp if d > 0)


def all_rings(a, b):
    letters = [(h, g) for h in (1, 2) for g in (0, 1, 2)]; rings = []
    def rec(w, sg):
        if len(w) == a:
            if sg == b and ns["tight"](w[-1], w[0]):
                tt = tuple(w)
                if min(tt[i:] + tt[:i] for i in range(a)) == tt:
                    rings.append(tt)
            return
        for c in letters:
            if sg + c[1] > b or sg + c[1] + 2 * (a - len(w) - 1) < b:
                continue
            if w and not ns["tight"](w[-1], c):
                continue
            w.append(c); rec(w, sg + c[1]); w.pop()
    rec([], 0)
    return rings


def main():
    a, b, t, count, seed = (int(x) for x in sys.argv[1:6]); allr = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    maxnodes = int(sys.argv[7]) if len(sys.argv) > 7 else 200000000
    rng = random.Random(seed); bound = (t * a + 4) // 3
    rings = all_rings(a, b) if allr else [ns["random_ring"](a, b, rng) for _ in range(count)]
    none = 0; lim = 0; over = 0; margin = {}; worst = None
    for w in rings:
        r = remainder_h(list(w), t)
        if r is None:
            none += 1; continue
        L2, d2 = ns["exact"](r[0], maxnodes)
        if d2 is None:
            lim += 1; continue
        assert L2 == r[1], (L2, r[1], w)
        m = bound - d2; margin[m] = margin.get(m, 0) + 1
        if m < 0:
            over += 1
        if worst is None or m < worst[0]:
            worst = (m, d2, L2, "".join("%d%d " % (h, g) for h, g in w))
    print("a=%d b=%d t=%d: rings %d%s, no remainder %d, node limit %d, d above floor((t a + 4)/3) = %d: %d" % (a, b, t, len(rings), " (all)" if allr else "", none, lim, bound, over))
    print("   margin (bound - d): " + "  ".join("%d: %d" % (k, margin[k]) for k in sorted(margin)))
    print("   least margin:", worst)


if __name__ == "__main__":
    main()
