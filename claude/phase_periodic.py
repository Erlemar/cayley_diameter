"""Phase-model cost of periodic tight rings w^k, by residue of b.  usage: phase_periodic.py amax_base total_max"""
import sys, itertools, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
letters = [(h, g) for h in (1, 2) for g in (0, 1, 2)]
def tight(prev, cur):
    return cur[1] <= prev[0] <= cur[1] + cur[0]
amax, tmax = int(sys.argv[1]), int(sys.argv[2])
seen = set(); rows = []
for a0 in range(1, amax + 1):
    for w in itertools.product(letters, repeat=a0):
        if not all(tight(w[i - 1], w[i]) for i in range(a0)):
            continue
        rots = [w[i:] + w[:i] for i in range(a0)]
        if min(rots) != w or any(w == w[:d] * (a0 // d) for d in range(1, a0) if a0 % d == 0):
            continue
        b0 = sum(g for h, g in w); e0 = sum(h for h, g in w)
        if b0 == 0:
            continue
        spec = ",".join("%d%d" % (h, g) for h, g in w)
        for k in range(1, tmax // a0 + 1):
            a, b, e = a0 * k, b0 * k, e0 * k
            if a < 6 or b < 6 or abs(a - b) > 4 or b > 17 or a > 17:
                continue
            r0 = int(subprocess.run([W + "phasemin.exe", "0", spec, str(k)], capture_output=True, text=True).stdout)
            r1 = int(subprocess.run([W + "phasemin.exe", "1", spec, str(k)], capture_output=True, text=True).stdout)
            best = min(x for x in (r0, r1) if x >= 0) if max(r0, r1) >= 0 else -1
            rows.append((b % 3, a % 3, 2 * best - e, spec, k, a, b, e, r0, r1))
for res in (0, 1, 2):
    sel = sorted([r for r in rows if r[0] == res], key=lambda r: -r[2])
    print("b = %d mod 3: %d rings; largest 2*minP - e:" % (res, len(sel)))
    for r in sel[:8]:
        print("   2P-e=%3d  (%s)^%d  a=%d b=%d e=%d  P right %d left %d" % (r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9]))
