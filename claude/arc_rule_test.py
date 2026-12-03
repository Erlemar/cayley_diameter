"""Test of the arc typing rule for commuting adjacent swaps.
x = rho_b * prod (p_j, p_j + 1).  Typing: swap tokens forced (L at p_j, R at p_j + 1); every free arc between
consecutive swaps is typed L^i R^j (or R^j L^i with flag), with the split chosen at random subject to the quota.
For each sample: W of that specific lift (typed_all.exe with TYPING) against e + delta.
usage: arc_rule_test.py n nswaps samples seed maxnodes [mode]   mode 0: L^i R^j, 1: R^j L^i, 2: random per arc"""
import os, random, subprocess, sys
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/typed_all.exe"

def main():
    n, k, samples, seed, maxnodes = [int(v) for v in sys.argv[1:6]]
    mode = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    rng = random.Random(seed)
    b = n // 2; a = n - b
    X = n * n // 4; delta = [3, 2, 4][X % 3]
    worst = None; hist = {}
    for it in range(samples):
        # choose k disjoint adjacent pairs on the cycle
        while True:
            starts = sorted(rng.sample(range(n), k))
            ok = all((starts[(i + 1) % k] - starts[i]) % n >= 2 for i in range(k)) if k > 1 else True
            if ok:
                break
        pi = list(range(n))
        for p in starts:
            q = (p + 1) % n
            pi[p], pi[q] = pi[q], pi[p]
        arr = [(pi[p] + b) % n for p in range(n)]
        typ = [None] * n
        for p in starts:
            typ[p] = "L"; typ[(p + 1) % n] = "R"
        arcs = []
        for i in range(k):
            s = (starts[i] + 2) % n; f = (starts[(i + 1) % k] - starts[i]) % n - 2
            if k == 1:
                f = n - 2
            arcs.append((s, f))
        freeL = b - k
        F = sum(f for s, f in arcs)
        # random split with sum of i's = freeL
        for _ in range(1000):
            iv = [rng.randint(0, f) for s, f in arcs]
            d = freeL - sum(iv)
            order = list(range(len(arcs))); rng.shuffle(order)
            for j in order:
                if d > 0:
                    add = min(d, arcs[j][1] - iv[j]); iv[j] += add; d -= add
                elif d < 0:
                    sub = min(-d, iv[j]); iv[j] -= sub; d += sub
            if d == 0:
                break
        for (s, f), i in zip(arcs, iv):
            m = mode if mode < 2 else rng.randint(0, 1)
            word = ("L" * i + "R" * (f - i)) if m == 0 else ("R" * (f - i) + "L" * i)
            for t in range(f):
                typ[(s + t) % n] = word[t]
        ty = "".join(typ)
        env = dict(os.environ); env["TYPING"] = ty
        out = subprocess.run([EXE, str(n), ",".join(map(str, arr)), str(maxnodes), "8"], capture_output=True, text=True, env=env).stdout
        if "W(lift)=" in out:
            Wv = int(out.split("W(lift)=")[1].split()[0])
            lift_len = int(out.split("lift length ")[1].split(",")[0])
        else:
            Wv = None
        L = X - k   # diagonal offset, e = k
        key = "limit/none" if Wv is None else Wv - (k + delta)
        hist[key] = hist.get(key, 0) + 1
        if Wv is None or Wv > k + delta:
            print("BAD", "W=%s" % Wv, "bound=%d" % (k + delta), "starts", starts, ty, flush=True)
    print("n=%d swaps=%d mode=%d samples=%d  histogram of W - (e + delta):" % (n, k, mode, samples), dict(sorted(hist.items(), key=lambda kv: str(kv[0]))))

main()
