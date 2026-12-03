"""Show the start phase (shortest sequence of right jumps under the potential rule that reaches a state to which
the sweep lemma applies) for tight rings, as arrangements.  usage: start_phase_show.py a ringfile first count"""
import subprocess, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/sweep_depth.exe"
a = int(sys.argv[1]); path = sys.argv[2]; first = int(sys.argv[3]); count = int(sys.argv[4])
rings = []
for line in open(path, encoding="utf-8"):
    v = [int(x) for x in line.split()]
    if len(v) == 2 * a:
        rings.append((v[0::2], v[1::2]))
shown = 0
for h, g in rings[first:]:
    b = sum(g); n = a + b
    if b % 3 or sum(x % 3 for x in h) % 2:
        continue
    gg.N, gg.A, gg.B = n, a, b
    word = "L" * g[a - 1]
    for i in range(a):
        word += "R"
        if i < a - 1:
            word += "L" * g[i]
    res = gg.build(word, h)
    if res is None:
        continue
    arr, pi = res
    if gg.lmin(arr) != a * b - sum(h):
        continue
    left = [p for p in range(n) if word[p] == "L"]
    out = subprocess.run([EXE, str(n), "14", "3000000"], input=",".join(map(str, arr)) + " " + " ".join(map(str, left)) + "\n",
                         capture_output=True, text=True).stdout.strip()
    print("h=%s g=%s   %s" % (h, g, out))
    # replay and print the arrangement with codes
    e = [(arr[p] - p) % n for p in range(n)]
    t = [p + e[p] - (n if p in left else 0) for p in range(n)]
    names = {}
    k = 0
    for p in range(n):
        if p not in left:
            names[t[p] % n] = "P%d" % k; k += 1
    def T(q): return t[q % n] + n * (q // n)
    def code(p):
        v = T(p); return sum(1 for q in range(p + 1, p + 3 * n) if T(q) < v)
    def show(tag):
        s = []
        for p in range(n):
            c = code(p)
            nm = names.get(t[p] % n)
            s.append("%s(%d)" % (nm, c) if nm else ("." if c == 0 else "l%d" % c))
        print("    %-5s %s" % (tag, " ".join(s)))
    show("start")
    if "path:" in out:
        for m in out.split("path:")[1].split():
            s0 = int(m.rstrip("*"))
            v = [T(s0 + i) for i in range(4)]
            for i in range(3):
                q = s0 + i; t[q % n] = v[i + 1] - n * (q // n)
            q = s0 + 3; t[q % n] = v[0] - n * (q // n)
            show(m)
    shown += 1
    if shown >= count:
        break
