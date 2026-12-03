"""Exact distance of random tight rings (tight2.exe), to see how far the waste is below the bump count e.
usage: tight_exact.py a b count seed [maxnodes]"""
import random, subprocess, sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"


def tight(prev, cur):
    return cur[1] <= prev[0] <= cur[1] + cur[0]


def random_ring(a, b, rng):
    letters = [(h, g) for h in (1, 2) for g in (0, 1, 2)]
    while True:
        w = [rng.choice(letters)]
        while len(w) < a:
            c = rng.choice(letters)
            if tight(w[-1], c):
                w.append(c)
        if tight(w[-1], w[0]) and sum(g for h, g in w) == b:
            return w


def build(w):
    """letters in reading order (leftwards); returns arr with arr[p] = target position of the token at p"""
    a = len(w); b = sum(g for h, g in w); n = a + b
    seq = []            # left to right: R_k then its g_k left-movers, k = a-1 .. 0
    for k in range(a - 1, -1, -1):
        seq.append(("R", k))
        seq.extend([("L", None)] * w[k][1])
    assert len(seq) == n
    skipped = [0] * n   # for left-movers: number of right-movers that skip them
    disp = [0] * n
    for p, (t, k) in enumerate(seq):
        if t == "R":
            h = w[k][0]; cnt = 0; q = p
            while cnt < h:
                q = (q - 1) % n
                if seq[q][0] == "L":
                    skipped[q] += 1; cnt += 1
            disp[p] = b - h
    for p, (t, k) in enumerate(seq):
        if t == "L":
            disp[p] = -(a - skipped[p])
    arr = [(p + disp[p]) % n for p in range(n)]
    assert sorted(arr) == list(range(n)), "not a permutation"
    return arr


def exact(arr, maxnodes):
    n = len(arr); s = ",".join(map(str, arr)); T = 0; L = None
    while True:
        out = subprocess.run([W + "tight2.exe", "one", str(n), str(T), s, str(maxnodes)], capture_output=True, text=True).stdout
        head = out.splitlines()[0].split()
        vals = dict(x.split("=") for x in head if "=" in x)
        L = int(vals["L"]); T = int(vals["T"])
        if "FOUND" in out:
            return L, T
        if "NODE LIMIT" in out:
            return L, None
        T += 2


def main():
    a, b, count, seed = (int(x) for x in sys.argv[1:5]); maxnodes = int(sys.argv[5]) if len(sys.argv) > 5 else 30000000
    rng = random.Random(seed); n = a + b; X = n * n // 4; D = (X + 4) // 3
    hist = {}; worst = None
    for it in range(count):
        w = random_ring(a, b, rng); arr = build(w)
        e = sum(h for h, g in w)
        L, d = exact(arr, maxnodes)
        assert L == a * b - e, (L, a * b - e, w)
        if d is None:
            print("node limit", w); continue
        Wst = 3 * d - L
        key = (e, Wst); hist[key] = hist.get(key, 0) + 1
        if worst is None or Wst - e > worst[0]:
            worst = (Wst - e, w, d)
    print("a=%d b=%d n=%d D=%d: (e, W): count" % (a, b, n, D))
    for key in sorted(hist):
        print("  e=%2d W=%2d : %d" % (key[0], key[1], hist[key]))
    print("largest W - e:", worst)


main()
