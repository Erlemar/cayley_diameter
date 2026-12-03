"""Random tight rings with more right-movers than left-movers: cut at a universal seam and check that the
automaton of Theorem 20 accepts from exactly that origin (xscan.exe).  usage: seam_test_neg.py a b count seed"""
import sys, random, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
a, b, count, seed = (int(x) for x in sys.argv[1:5]); rng = random.Random(seed)
seams = {}
for line in open(W + "sx_blk.txt", encoding="utf-8"):
    f, ls = line.split(); seams.setdefault(len(f), {})[f] = int(ls)
rings = []
while len(rings) < count:
    w = ns["random_ring"](a, b, rng)
    if sum(h for h, g in w) % 2 == 0:
        rings.append(w)
inp = "\n".join(" ".join("%d;%d" % (h, g) for h, g in w) for w in rings) + "\n"
out = subprocess.run([W + "xscan.exe", W + "xdfa_blk.bin"], input=inp, capture_output=True, text=True).stdout.splitlines()
with_seam = 0; cuts = 0; cuts_ok = 0; noseam = 0
for w, line in zip(rings, out):
    acc = set(int(x) for x in line.split(":")[1].split())
    s = "".join(str((h - 1) * 3 + g) for h, g in w); n = len(s); found = False
    for p in range(n):
        for l, tab in seams.items():
            f = "".join(s[(p + i) % n] for i in range(l))
            if f in tab:
                found = True; cuts += 1
                if (p + tab[f]) % n in acc:
                    cuts_ok += 1
    if found:
        with_seam += 1
    else:
        noseam += 1
print("a=%d b=%d: rings %d, with a universal seam %d (none: %d); seam cuts %d, accepted at the cut %d" % (a, b, len(rings), with_seam, noseam, cuts, cuts_ok))
