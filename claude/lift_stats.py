"""For random tight rings: the lift used by an optimal word (tight2.exe).  usage: lift_stats.py a b count seed"""
import sys, random, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)


def afflen(disp):
    m = len(disp); tot = 0
    for p in range(m):
        for q in range(p + 1, m):
            tot += abs(((q + disp[q]) - (p + disp[p])) // m)
    return tot


def word_of(arr, maxnodes="300000000"):
    n = len(arr); T = 0
    while True:
        out = subprocess.run([W + "tight2.exe", "one", str(n), str(T), ",".join(map(str, arr)), maxnodes], capture_output=True, text=True).stdout
        head = out.splitlines()[0].split(); vals = dict(x.split("=") for x in head if "=" in x); T = int(vals["T"])
        if "FOUND" in out:
            return [l for l in out.splitlines() if l.startswith("FOUND")][0].split(":")[1].split()
        if "NODE LIMIT" in out:
            return None
        T += 2


def lift_of(n, moves):
    tokat = list(range(n)); total = [0] * n
    for mv in moves:
        s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
        ts = [tokat[p] for p in ps]
        if right:
            total[ts[0]] += 3
            for t in ts[1:]:
                total[t] -= 1
            tokat[ps[0]], tokat[ps[1]], tokat[ps[2]], tokat[ps[3]] = ts[1], ts[2], ts[3], ts[0]
        else:
            total[ts[3]] -= 3
            for t in ts[:3]:
                total[t] += 1
            tokat[ps[0]], tokat[ps[1]], tokat[ps[2]], tokat[ps[3]] = ts[3], ts[0], ts[1], ts[2]
    return total


def main():
    a, b, count, seed = (int(x) for x in sys.argv[1:5]); rng = random.Random(seed); n = a + b
    tab = {}
    for it in range(count):
        w = ns["random_ring"](a, b, rng); arr = ns["build"](w); e = sum(h for h, g in w)
        moves = word_of(arr)
        if moves is None:
            continue
        total = lift_of(n, moves); l = afflen(total); L = a * b - e; d = len(moves)
        nret = sum(1 for p in range(n) if abs(total[p] - ((arr[p] - p) % n if (arr[p] - p) % n == total[p] else total[p])) and False)
        emin = [(arr[p] - p) % n for p in range(n)]
        ret = sum(1 for p in range(n) if total[p] not in (emin[p], emin[p] - n))
        K = sum(1 for p in range(n) if total[p] < 0)
        key = (3 * d - L, l - L, 3 * d - l)
        tab.setdefault(key, []).append((e, K, w))
    print("a=%d b=%d: (W, lift excess, waste inside the lift): count; e range; left-movers in the lift" % (a, b))
    for key in sorted(tab):
        es = [x[0] for x in tab[key]]; ks = sorted(set(x[1] for x in tab[key]))
        print("  W=%2d  excess %2d  inside %2d : %3d   e %d..%d  K %s" % (key[0], key[1], key[2], len(es), min(es), max(es), ks))


main()
