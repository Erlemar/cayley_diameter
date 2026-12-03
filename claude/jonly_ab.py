"""Right-jump-only words (jonly.exe, potential rule) on random tight rings with given a, b (3 | b).
usage: jonly_ab.py a b count seed [mode=0] [maxnodes=3000000]"""
import sys, random, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
a, b, count, seed = (int(x) for x in sys.argv[1:5]); mode = sys.argv[5] if len(sys.argv) > 5 else "0"
maxnodes = sys.argv[6] if len(sys.argv) > 6 else "3000000"
rng = random.Random(seed); n = a + b; lines = []; rings = []; seen = set()
tries = 0
while len(lines) < count and tries < 200 * count:
    tries += 1
    w = ns["random_ring"](a, b, rng)
    key = min(tuple(w[i:] + w[:i]) for i in range(a))
    if key in seen:
        continue
    seen.add(key)
    e = sum(h for h, g in w)
    if e % 2:
        continue
    arr = ns["build"](w)
    seq = []
    for k in range(a - 1, -1, -1):
        seq.append("R"); seq.extend(["L"] * w[k][1])
    left = [p for p in range(n) if seq[p] == "L"]
    lines.append(",".join(map(str, arr)) + " " + " ".join(map(str, left))); rings.append(w)
out = subprocess.run([W + "jonly.exe", str(n), mode, maxnodes], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
res = {"FOUND": 0, "NONE": 0, "LIMIT": 0}; bad = []
for w, line in zip(rings, out.splitlines()):
    for k in res:
        if k in line:
            res[k] += 1
            if k != "FOUND" and len(bad) < 6:
                bad.append((k, "".join("%d%d " % (h, g) for h, g in w)))
print("a=%d b=%d: rings with even e %d: %s" % (a, b, len(lines), res))
for x in bad:
    print("   ", x)
print(out.splitlines()[0] if out else "no output")
