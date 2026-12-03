"""Test of the potential rule for right-jumps-only words on lifts without same-type crossings (3 | b).

Random instances: a cyclic word of a right-movers and b left-movers, right-mover i skips h_i left-movers directly
to its left.  Kept if the lift is minimal and the sum of (h_i mod 3) is even.  For each instance jonly.exe looks
for a right-jumps-only word in which every move of type (a) pairs two tokens whose codes are not divisible by 3.
Such a word has waste exactly sum (h_i mod 3) <= e.

usage: jonly_test.py n samples seed [mode] [hmax] [maxnodes]
"""
import random
import subprocess
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg

EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/jonly.exe"


def main():
    n, samples, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    mode = sys.argv[4] if len(sys.argv) > 4 else "0"
    hmax = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    maxnodes = sys.argv[6] if len(sys.argv) > 6 else "3000000"
    a = b = n // 2
    gg.N, gg.A, gg.B = n, a, b
    rng = random.Random(seed)
    lines = []
    meta = []
    tries = 0
    while len(lines) < samples and tries < 200000:
        tries += 1
        pos = sorted(rng.sample(range(n - 1), b))
        word = "".join("L" if p in pos else "R" for p in range(n - 1)) + "R"
        h = [rng.randint(0, hmax) for _ in range(a)]
        if sum(v % 3 for v in h) % 2 or sum(h) == 0:
            continue
        res = gg.build(word, h)
        if res is None:
            continue
        arr, pi = res
        if gg.lmin(arr) != a * b - sum(h):
            continue
        left = [p for p in range(n) if word[p] == "L"]
        lines.append(",".join(map(str, arr)) + " " + " ".join(map(str, left)))
        meta.append((word, h))
    out = subprocess.run([EXE, str(n), mode, maxnodes], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
    stats = {}
    shown = 0
    for (word, h), ln in zip(meta, out.splitlines()):
        psi = int(ln.split("psi=")[1].split()[0])
        if "FOUND" in ln:
            na = int(ln.split("typeA=")[1].split()[0])
            key = "found, waste = psi" if 2 * na == psi else "found, other"
        elif "LIMIT" in ln:
            key = "limit"
        else:
            key = "none"
        stats[key] = stats.get(key, 0) + 1
        if key != "found, waste = psi" and shown < 8:
            shown += 1
            print("   %s: word %s h=%s e=%d psi=%d" % (key, word, h, sum(h), psi))
    print("n=%d mode=%s hmax=%d: %d instances: %s" % (n, mode, hmax, len(meta), stats))


if __name__ == "__main__":
    main()
