"""Rings (h;g tokens, reading order): for each origin accepted by the automaton (xscan.exe) search a lap with a loan
from that origin (lapx3.search) and replay it on real tokens.  usage: replay_rings.py ringfile dump [maxrings]"""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.path.insert(0, W)
import lapx3
H = lapx3.H; G = lapx3.G
rings = []
for line in open(sys.argv[1], encoding="utf-8"):
    toks = line.split()
    if toks:
        rings.append([(int(t[0]) - 1) * 3 + int(t[2]) for t in toks])
if len(sys.argv) > 3:
    rings = rings[:int(sys.argv[3])]
inp = "\n".join(" ".join("%d;%d" % (H[c], G[c]) for c in w) for w in rings) + "\n"
out = subprocess.run([W + "xscan.exe", W + sys.argv[2]], input=inp, capture_output=True, text=True).stdout.splitlines()
tot = 0; noorigin = 0; ok = 0; origins_tried = 0; origins_ok = 0; bad = []
for w, line in zip(rings, out):
    a = len(w); b = sum(G[c] for c in w); tot += 1
    acc = [int(x) for x in line.split(":")[1].split()]
    if not acc:
        noorigin += 1; continue
    hh = [H[w[a - 1 - r]] for r in range(a)]; gg = [G[w[a - 1 - r]] for r in range(a)]
    good = False
    for k0 in acc:
        o = (a - 1 - k0) % a; origins_tried += 1
        ops = lapx3.search(hh, gg, o, 5, 3)
        if ops is None:
            bad.append((a, b, k0, "no schedule")); continue
        R = lapx3.replay(hh, gg, o, ops)
        psi = sum((x - b) % 3 for x in hh)
        if R.moves != (a * b - sum(hh) + psi) // 3 or 2 * R.typea != psi:
            bad.append((a, b, k0, "wrong count")); continue
        origins_ok += 1; good = True
    if good:
        ok += 1
print("rings %d: without an accepted origin %d; replayed on real tokens in ab/3 moves from an accepted origin %d; origins tried %d, replayed %d; problems %d" % (tot, noorigin, ok, origins_tried, origins_ok, len(bad)))
for x in bad[:8]:
    print("   ", x)
