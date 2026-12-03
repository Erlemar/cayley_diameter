"""Random tight rings with given a, b against the one-lap automaton of Theorem 20 (xscan.exe).
usage: xscan_ab.py dump a b count seed [evenonly=1]"""
import sys, random, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
dump = sys.argv[1]; a, b, count, seed = (int(x) for x in sys.argv[2:6]); evenonly = int(sys.argv[6]) if len(sys.argv) > 6 else 1
rng = random.Random(seed); rings = []; seen = set(); tries = 0
while len(rings) < count and tries < 300 * count:
    tries += 1
    w = ns["random_ring"](a, b, rng)
    key = min(tuple(w[i:] + w[:i]) for i in range(a))
    if key in seen:
        continue
    seen.add(key)
    if evenonly and sum(h for h, g in w) % 2:
        continue
    rings.append(w)
inp = "\n".join(" ".join("%d;%d" % (h, g) for h, g in w) for w in rings) + "\n"
out = subprocess.run([W + "xscan.exe", W + dump], input=inp, capture_output=True, text=True).stdout.splitlines()
none = [w for w, line in zip(rings, out) if line.split(":")[1].strip() == ""]
print("a=%d b=%d: rings %d (even e only: %d), without an accepted origin: %d" % (a, b, len(rings), evenonly, len(none)))
for w in none[:8]:
    print("    " + " ".join("%d;%d" % (h, g) for h, g in w))
if out:
    print("  sample line:", out[0][:100])
