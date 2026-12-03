"""Check of the seam table on real rings: rings with one left-mover in every gap, a = 1 mod 3.  For every necklace
of needs (or a random sample) and every place q and offset for which the table says that the closing part is
universal, the true line (remainder after (a-4)/3 laps) must be sorted within the budget.  The line is solved
exactly (monotone moves, time limit for each line).
usage: alt_ring_verify.py a tablefile [sample=0 (all necklaces)] [seed] [seconds=30] [workers=6]"""
import sys, subprocess, itertools, random
from concurrent.futures import ThreadPoolExecutor
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
a = int(sys.argv[1]); table = sys.argv[2]; sample = int(sys.argv[3]) if len(sys.argv) > 3 else 0
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1; TL = int(sys.argv[5]) if len(sys.argv) > 5 else 30; NW = int(sys.argv[6]) if len(sys.argv) > 6 else 6
assert a % 3 == 1 and a >= 13
n = 2 * a; p = (a - 4) // 3; budget = (a * a + 4) // 3 - p * a
res = {}
for line in open(table, encoding="utf-8"):
    hc, off, hrho, ctx, r = line.split()
    res.setdefault((hc, int(off), int(hrho)), []).append(int(r))
univ = {k for k, v in res.items() if all(r >= 0 for r in v)}
if sample:
    rng = random.Random(seed); words = [tuple(rng.choice((1, 2)) for _ in range(a)) for _ in range(sample)]
else:
    seen = set(); words = []
    for hs in itertools.product((1, 2), repeat=a):
        c = min(hs[k:] + hs[:k] for k in range(a))
        if c not in seen:
            seen.add(c); words.append(c)
jobs = []
for hs in words:
    for q in range(a):
        for off in (1, 2):
            hc = "".join(str(hs[(q + j) % a]) for j in (1, 2, 3, 4))
            if (hc, off, hs[q]) in univ:
                jobs.append((hs, q, off))


def check(job):
    hs, q, off = job
    w = [(hs[a - 1 - k], 1) for k in range(a)]
    seq, disp = nsd["ring_disp"](w)
    arr = [(x + disp[x]) % n for x in range(n)]
    pr = 2 * q; pl = (2 * (q + off) + 1) % n
    typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
    lefts = [x for x in range(n) if typ[x] == "L"]
    y = g["remainder"](n, arr, lefts, p)
    if y is None:
        return job, "noline"
    base = (2 * q + 2) % n
    rk = [(y[(base + i) % n] - base) % n for i in range(n)]
    if max(abs(rk[i] - i) for i in range(n)) >= n // 2:
        return job, "noline"
    try:
        out = subprocess.run([W + "segcost2.exe", "line", ",".join(map(str, rk)), str(budget)], capture_output=True, text=True, timeout=TL).stdout
    except subprocess.TimeoutExpired:
        return job, "timeout"
    M = int(out.split()[0].split("=")[1])
    return job, ("ok" if M >= 0 else "OVER")


cnt = {}
with ThreadPoolExecutor(max_workers=NW) as ex:
    for job, r in ex.map(check, jobs):
        cnt[r] = cnt.get(r, 0) + 1
        if r in ("OVER", "noline"):
            print("   %s: needs %s place %d offset %d" % (r, "".join(map(str, job[0])), job[1], job[2]), flush=True)
print("a = %d: words %d, lines predicted to be within the budget %d: %s" % (a, len(words), len(jobs), ", ".join("%s %d" % kv for kv in sorted(cnt.items()))))
