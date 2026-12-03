"""Laps plus a thin remainder.  For a tight ring x and s = a mod 3 (s = 1..9): after (a - s)/3 laps of left jumps
the right-mover in slot m still has to pass (left-movers between slot m and slot m+s) - h_(m+s) left-movers.
That local permutation y_s is built and its exact waste compared with the exact waste of x.
usage: thin_remainder.py a b count seed [smax=9]"""
import sys, random, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)


def remainder(w, s):
    a = len(w); b = sum(g for h, g in w); n = a + b
    seq = []; hs = []
    for k in range(a - 1, -1, -1):
        seq.append("R"); hs.append(w[k][0]); seq.extend(["L"] * w[k][1])
    rpos = [p for p in range(n) if seq[p] == "R"]
    disp = [0] * n
    for m in range(a):
        home = (m + s) % a
        between = (rpos[home] - rpos[m]) % n - s          # left-movers between slot m and slot m+s
        if s % a == 0:
            between = b * (s // a)
        code = between - hs[home]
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


def main():
    a, b, count, seed = (int(x) for x in sys.argv[1:5]); smax = int(sys.argv[5]) if len(sys.argv) > 5 else 9
    rng = random.Random(seed); rows = {}
    for it in range(count):
        w = ns["random_ring"](a, b, rng); arr = ns["build"](w); e = sum(h for h, g in w)
        L, d = ns["exact"](arr, 200000000)
        if d is None:
            continue
        Wx = 3 * d - L; res = []
        for s in range(1, smax + 1):
            if (a - s) % 3:
                continue
            r = remainder(w, s)
            if r is None:
                res.append((s, None)); continue
            arr_y, Ly = r
            L2, d2 = ns["exact"](arr_y, 200000000)
            res.append((s, None if d2 is None else (3 * d2 - L2, L2 == Ly)))
        vals = [v[0] for s, v in res if v is not None]
        best = min(vals) if vals else None
        key = (Wx, best)
        rows.setdefault(key, []).append((e, w, res))
    print("a=%d b=%d: (exact W of x, least W of a remainder y_s): count; one example with W(y_s) by s" % (a, b))
    for key in sorted(rows, key=lambda t: (t[0], -1 if t[1] is None else t[1])):
        e, w, res = rows[key][0]
        print("  W(x)=%2d  min W(y)=%s : %3d   e.g. e=%d  %s  %s" % (key[0], key[1], len(rows[key]), e, " ".join("s%d:%s" % (s, "-" if v is None else v[0]) for s, v in res), "".join("%d%d " % (h, g) for h, g in w)))


main()
