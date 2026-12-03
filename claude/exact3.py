"""Exact distance with tight3.exe (class-flow bound only when 3 | n).  Functions for import, and a small command line:
exact3.py ring ringspec...      full rings
exact3.py thin t ringspec...    mirror thin remainders z_t
exact3.py arr "a0,a1,..."       a permutation given by its target array"""
import subprocess, sys, time
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)


def exact3(arr, maxnodes=2000000000, exe="tight3.exe"):
    n = len(arr); s = ",".join(map(str, arr)); T = 0
    while True:
        out = subprocess.run([W + exe, "one", str(n), str(T), s, str(maxnodes)], capture_output=True, text=True).stdout
        head = out.splitlines()[0].split()
        vals = dict(x.split("=") for x in head if "=" in x)
        L = int(vals["L"]); T = int(vals["T"])
        if "FOUND" in out:
            line = [l for l in out.splitlines() if l.startswith("FOUND")][0]
            return L, T, line.split(":")[1].split()
        if "NODE LIMIT" in out:
            return L, None, None
        T += 2


def parse(spec):
    body, rep = (spec.split("x") + ["1"])[:2]
    return [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "arr":
        arr = list(map(int, sys.argv[2].split(",")))
        L, d, word = exact3(arr); print("n=%d L=%d d=%s W=%s" % (len(arr), L, d, None if d is None else 3 * d - L))
    elif mode == "ring":
        for spec in sys.argv[2:]:
            w = parse(spec); a = len(w); b = sum(g for h, g in w); e = sum(h for h, g in w)
            arr = ns["build"](w); t0 = time.time(); L, d, word = exact3(arr)
            L2, d2 = ns["exact"](arr, 2000000000)
            print("%-34s a=%d b=%d n=%d e=%d L=%d  tight3: d=%s W=%s   tight2: d=%s W=%s   budget floor((ab+4)/3)=%d  %.1fs" % (spec, a, b, a + b, e, L, d, None if d is None else 3 * d - L, d2, None if d2 is None else 3 * d2 - L, (a * b + 4) // 3, time.time() - t0), flush=True)
    elif mode == "thin":
        t = int(sys.argv[2])
        src2 = open(W + "thin_h.py", encoding="utf-8").read()
        ns2 = {"__name__": "thin_h"}; exec(compile(src2, "thin_h", "exec"), ns2)
        for spec in sys.argv[3:]:
            w = parse(spec); a = len(w); b = sum(g for h, g in w)
            arr, L0 = ns2["remainder_h"](w, t); t0 = time.time(); L, d, word = exact3(arr)
            L2, d2 = ns["exact"](arr, 2000000000)
            print("%-34s a=%d b=%d n=%d  z_%d: L=%d  tight3: d=%s   tight2: d=%s   a+3=%d  budget floor((%da+4)/3)=%d  %.1fs" % (spec, a, b, a + b, t, L, d, d2, a + 3, t, (t * a + 4) // 3, time.time() - t0), flush=True)
