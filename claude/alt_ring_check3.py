"""Rings with one left-mover in every gap, needs 1 or 2, any a not divisible by 3: for every necklace of needs, look
for a retyped pair (rho* = R_q, lambda* = one of the next left-movers) and a cut at a block whose line (remainder
after (a - t)/3 laps, t = 4 for a = 1 mod 3 and t = 5 for a = 2 mod 3) is sorted within the budget
floor((a^2+4)/3) - a (a-t)/3 by monotone moves (exact search, time limit for each line).
alt_ring_check3: also the WIDE lines of width 5: when the right-mover before the block has need 1, it jumps over the
block once more (one move, the budget of the line is one less) and the line is cut before it.
usage: alt_ring_check3.py a [seconds per line=20] [workers=6] [maxoff=4]"""
import sys, subprocess, itertools
from concurrent.futures import ThreadPoolExecutor
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
a = int(sys.argv[1]); TL = int(sys.argv[2]) if len(sys.argv) > 2 else 20; NW = int(sys.argv[3]) if len(sys.argv) > 3 else 6; MAXOFF = int(sys.argv[4]) if len(sys.argv) > 4 else 4
assert a % 3 != 0
t = 4 if a % 3 == 1 else 5
n = 2 * a; p = (a - t) // 3; budget = (a * a + 4) // 3 - p * a


def necklaces():
    seen = set()
    for hs in itertools.product((1, 2), repeat=a):
        c = min(hs[k:] + hs[:k] for k in range(a))
        if c not in seen:
            seen.add(c); yield c


def check(hs):
    w = [(hs[a - 1 - k], 1) for k in range(a)]
    seq, disp = nsd["ring_disp"](w)
    arr = [(x + disp[x]) % n for x in range(n)]
    tried = 0; timeouts = 0; best = None
    for q in range(a):
        for off in range(0, MAXOFF + 1):
            pr = 2 * q; pl = (2 * (q + off) + 1) % n
            typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
            lefts = [x for x in range(n) if typ[x] == "L"]
            y = g["remainder"](n, arr, lefts, p)
            if y is None:
                continue
            for s in range(n):
                if not (typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L"):
                    continue
                base = (s + 4) % n
                rk = [(y[(base + i) % n] - base) % n for i in range(n)]
                bud = budget
                if max(abs(rk[i] - i) for i in range(n)) >= n // 2:
                    # wide line: the right-mover at s jumps over the block once more
                    y2 = list(y)
                    t0, t1, t2, t3 = y2[s % n], y2[(s + 1) % n], y2[(s + 2) % n], y2[(s + 3) % n]
                    y2[s % n], y2[(s + 1) % n], y2[(s + 2) % n], y2[(s + 3) % n] = t1, t2, t3, t0
                    base = (s + 3) % n
                    rk = [(y2[(base + i) % n] - base) % n for i in range(n)]
                    bud = budget - 1
                    if max(abs(rk[i] - i) for i in range(n)) >= n // 2:
                        continue
                tried += 1
                try:
                    out = subprocess.run([W + "segcost2.exe", "line", ",".join(map(str, rk)), str(bud)], capture_output=True, text=True, timeout=TL).stdout
                except subprocess.TimeoutExpired:
                    timeouts += 1; continue
                M = int(out.split()[0].split("=")[1])
                if M >= 0:
                    return hs, True, (q, off, M), tried, timeouts
    return hs, False, None, tried, timeouts


todo = list(necklaces()); good = 0; bad = []
with ThreadPoolExecutor(max_workers=NW) as ex:
    for hs, ok, info, tried, timeouts in ex.map(check, todo):
        if ok:
            good += 1
        else:
            bad.append(("".join(map(str, hs)), tried, timeouts))
print("a = %d (width %d): necklaces %d, budget of the line %d; with a seam within the budget: %d" % (a, t, len(todo), budget, good))
for b in bad[:20]:
    print("   no seam found for needs %s (lines tried %d, time limit hit %d)" % b)
