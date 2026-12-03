"""Parallel depth of the start phase on tight rings.

For every valid tight ring take the shortest start phase found by sweep_depth.exe (right jumps under the
potential rule up to a state where the sweep lemma applies) and pack its jumps into rounds: a jump goes into the
earliest round after all earlier jumps that touch one of its four positions (before or after the jump).
Reports the distribution of the number of rounds and of the number of jumps per right-mover.

usage: round_depth.py a ringfile [maxrings]
"""
import subprocess
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg

EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/sweep_depth.exe"


def main():
    a = int(sys.argv[1])
    path = sys.argv[2]
    maxr = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
    lines = []
    meta = []
    for line in open(path, encoding="utf-8"):
        v = [int(x) for x in line.split()]
        if len(v) != 2 * a:
            continue
        h, g = v[0::2], v[1::2]
        b = sum(g)
        n = a + b
        if b % 3 or sum(h) % 2:
            continue
        gg.N, gg.A, gg.B = n, a, b
        word = "L" * g[a - 1]
        for i in range(a):
            word += "R"
            if i < a - 1:
                word += "L" * g[i]
        res = gg.build(word, h)
        if res is None or gg.lmin(res[0]) != a * b - sum(h):
            continue
        arr = res[0]
        left = [p for p in range(n) if word[p] == "L"]
        lines.append(",".join(map(str, arr)) + " " + " ".join(map(str, left)))
        meta.append((h, g, n, arr, set(left)))
        if len(lines) >= maxr:
            break
    n = meta[0][2]
    out = subprocess.run([EXE, str(n), "14", "3000000"], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
    rounds_hist = {}
    jumps_hist = {}
    worst = None
    for (h, g, _n, arr, left), ln in zip(meta, out.splitlines()):
        if "path:" not in ln:
            rounds_hist["none"] = rounds_hist.get("none", 0) + 1
            continue
        moves = [int(m.rstrip("*")) for m in ln.split("path:")[1].split()]
        # replay, tracking which token (by target) jumps and the last round in which each position was touched
        e = [(arr[p] - p) % n for p in range(n)]
        t = [p + e[p] - (n if p in left else 0) for p in range(n)]
        last_touch = [0] * n
        per_token = {}
        rmax = 0
        for s in moves:
            pos = [(s + i) % n for i in range(4)]
            r = 1 + max(last_touch[q] for q in pos)
            for q in pos:
                last_touch[q] = r
            rmax = max(rmax, r)
            tok = t[s % n] % n
            per_token[tok] = per_token.get(tok, 0) + 1
            vals = [t[q] + n * ((s + i) // n) for i, q in enumerate(pos)]
            new = [vals[1], vals[2], vals[3], vals[0]]
            for i, q in enumerate(pos):
                t[q] = new[i] - n * ((s + i) // n)
        rounds_hist[rmax] = rounds_hist.get(rmax, 0) + 1
        mj = max(per_token.values())
        jumps_hist[mj] = jumps_hist.get(mj, 0) + 1
        if worst is None or rmax > worst[0]:
            worst = (rmax, h, g, ln.strip())
    print("a=%d n=%d: %d rings" % (a, n, len(meta)))
    print("   rounds: %s" % dict(sorted(rounds_hist.items(), key=lambda kv: str(kv[0]))))
    print("   largest number of jumps by one right-mover: %s" % dict(sorted(jumps_hist.items())))
    print("   worst: %s" % (worst,))


if __name__ == "__main__":
    main()
