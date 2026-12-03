"""Rings with one left-mover in every gap (pattern RLRL...), needs 1 or 2, a = b = 1 mod 3: for every necklace of needs,
look for a retyped pair (rho* = R_q, lambda* = l_(q+1) or l_(q+2)) whose line (remainder after (a-4)/3 laps) is
sorted within the budget floor((a^2+4)/3) - a (a-4)/3 by monotone moves (exact search on the line, with a time limit
for each line).  usage: alt_ring_check.py a [seconds per line=20] [workers=6]"""
import sys, subprocess, itertools
from concurrent.futures import ThreadPoolExecutor
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
a = int(sys.argv[1]); TL = int(sys.argv[2]) if len(sys.argv) > 2 else 20; NW = int(sys.argv[3]) if len(sys.argv) > 3 else 6
assert a % 3 == 1
n = 2 * a; p = (a - 4) // 3; budget = (a * a + 4) // 3 - p * a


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
    psi = sum(hs); tried = 0; timeouts = 0
    for q in range(a):
        for off in (1, 2):
            pr = 2 * q; pl = (2 * (q + off) + 1) % n
            typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
            lefts = [x for x in range(n) if typ[x] == "L"]
            y = g["remainder"](n, arr, lefts, p)
            if y is None:
                continue
            base = (2 * q + 2) % n
            rk = [(y[(base + i) % n] - base) % n for i in range(n)]
            if max(abs(rk[i] - i) for i in range(n)) >= n // 2:
                continue
            tried += 1
            try:
                out = subprocess.run([W + "segcost2.exe", "line", ",".join(map(str, rk)), str(budget)], capture_output=True, text=True, timeout=TL).stdout
            except subprocess.TimeoutExpired:
                timeouts += 1; continue
            M = int(out.split()[0].split("=")[1])
            if M >= 0:
                return hs, True, (q, off, M), tried, timeouts
    return hs, False, None, tried, timeouts


todo = list(necklaces()); good = 0; bad = []; first = {}
with ThreadPoolExecutor(max_workers=NW) as ex:
    for hs, ok, info, tried, timeouts in ex.map(check, todo):
        if ok:
            good += 1; first[info[0] if info[0] < 3 else 3] = first.get(info[0] if info[0] < 3 else 3, 0) + 1
        else:
            bad.append(("".join(map(str, hs)), tried, timeouts))
print("a = %d: necklaces %d, budget of the line %d; with a seam within the budget: %d" % (a, len(todo), budget, good))
for b in bad[:20]:
    print("   no seam found for needs %s (lines tried %d, time limit hit %d)" % b)
