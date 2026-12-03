"""Deterministic first laps for tight rings, then the single-lap test of laps.exe on the result.

Rule LEAD (greedy pairs without a packet): go through the right-movers from right to left, starting at origin o
(the right-mover o+1 stays where it is).  If the current right-mover C and its left neighbour B are both needy,
at most two left-movers stand between them and at least two stand after C (counting the advance of the
right-mover handled before), both advance by 2 and lose one need.  Otherwise C stays.
Variants: mode 1 as above; mode 2: a right-mover that is not paired hops (advance 3) when three left-movers stand
after it.
usage: lap1_rule.py a ringfile mode [maxrings] [K]"""
import subprocess, sys
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/laps.exe"
a = int(sys.argv[1]); path = sys.argv[2]; mode = int(sys.argv[3])
maxr = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 9
K = sys.argv[5] if len(sys.argv) > 5 else "3"

def lap1(h, g, o, mode):
    nu = list(h); gam = list(g); adv = [0] * a
    k = 0
    while k < a - 1:                      # the last right-mover (o+1) never moves
        c = (o - k) % a; b = (c - 1) % a; nxt = (c + 1) % a
        room = gam[c] + adv[nxt]
        if k < a - 2 and nu[c] > 0 and nu[b] > 0 and gam[b] <= 2 and room >= 2:
            adv[c] = 2; adv[b] = 2; nu[c] -= 1; nu[b] -= 1
            k += 2
            continue
        if mode == 2 and room >= 3:
            adv[c] = 3
        k += 1
    newg = [gam[i] + adv[(i + 1) % a] - adv[i] for i in range(a)]
    if min(newg) < 0:
        return None
    return nu, newg

rings = []
for line in open(path, encoding="utf-8"):
    v = [int(x) for x in line.split()]
    if len(v) != 2 * a:
        continue
    rings.append((v[0::2], v[1::2]))
    if len(rings) >= maxr:
        break
# for every ring: is there an origin o such that lap1 then one lap works?
lines = []; owner = []
for idx, (h, g) in enumerate(rings):
    for o in range(a):
        res = lap1(h, g, o, mode)
        if res is None:
            continue
        nu, newg = res
        if max(newg) > 9:
            continue
        lines.append(" ".join("%d %d" % (nu[i], newg[i]) for i in range(a)))
        owner.append(idx)
out = subprocess.run([EXE, str(a), "0", "300000", "1", K, "0", "0"], input="\n".join(lines) + "\n", capture_output=True, text=True).stdout
good = set()
for ln in out.splitlines():
    if ln.startswith("ring ") and "one lap from" in ln:
        i = int(ln.split()[1].rstrip(":")) - 1
        good.add(owner[i])
print("a=%d mode=%d: rings %d, solved by rule lap + one lap: %d" % (a, mode, len(rings), len(good)))
bad = [i for i in range(len(rings)) if i not in good]
for i in bad[:6]:
    print("   not solved: " + " ".join("%d;%d" % (rings[i][0][j], rings[i][1][j]) for j in range(a)))
