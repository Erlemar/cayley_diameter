"""Run mono_one on a sample of ranks from a BFS layer file (u64 ranks).
usage: mono_layers.py N T layer.bin step maxnodes"""
import struct
import subprocess
import sys
from math import factorial
from collections import Counter

EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/mono_one.exe"


def unrank(r, n):
    avail = list(range(n))
    out = []
    for i in range(n):
        f = factorial(n - 1 - i)
        d = r // f
        r -= d * f
        out.append(avail.pop(d))
    return out


def main():
    n, T, path, step, maxnodes = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5]
    data = open(path, "rb").read()
    ranks = struct.unpack("<%dQ" % (len(data) // 8), data)
    res = Counter()
    bad = []
    tested = 0
    for i in range(0, len(ranks), step):
        arr = unrank(ranks[i], n)
        out = subprocess.run([EXE, str(n), str(T), ",".join(map(str, arr)), maxnodes, "20000"],
                             capture_output=True, text=True).stdout
        tested += 1
        key = "OTHER"
        for line in out.splitlines():
            if line.startswith("FOUND"):
                ex = line.split("lift excess ")[1].split(",")[0]
                m1 = line.split("type -1: ")[1].split(",")[0]
                key = "FOUND excess=%s m1=%s" % (ex, m1)
            elif line.startswith("EXHAUSTED"):
                key = "EXHAUSTED"
            elif line.startswith("LIMIT"):
                key = "LIMIT"
        res[key] += 1
        if not key.startswith("FOUND"):
            bad.append((ranks[i], arr))
    print("n=%d T=%d layer size %d tested %d" % (n, T, len(ranks), tested))
    for k in sorted(res):
        print("  %-28s %d" % (k, res[k]))
    for r, arr in bad[:5]:
        print("  not found: rank", r, arr)


main()
