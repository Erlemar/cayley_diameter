"""Check of a seam table (seamtest3c) on real rings: random cyclic tight words over an alphabet with a right-movers
and b = 1 mod 3 left-movers; for every place and offset whose seam the table calls universal, the true line
(remainder after (b-4)/3 laps) must be sorted within the budget floor((ab+4)/3) - a (b-4)/3 (exact search, time
limit for each line).
seam_verify4: with the wide seams of width 5 (seam_lib4, seamtest7).
seam_verify3: the same for both widths (b = 1 or 2 mod 3) and for tables with guard rows (seamtest5, seamtest6).
usage: seam_verify3.py tablefile alphabetmask a b count seed [seconds=30] [maxK=6] [guard=0]"""
import sys, subprocess, random
from concurrent.futures import ThreadPoolExecutor
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.path.insert(0, W)
import seam_lib4 as seam_lib2
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
table, MASK, a, b, count, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
TL = int(sys.argv[7]) if len(sys.argv) > 7 else 30; MAXK = int(sys.argv[8]) if len(sys.argv) > 8 else 6
GUARD = int(sys.argv[9]) if len(sys.argv) > 9 else 0
assert b % 3 in (1, 2)
TT = 4 if b % 3 == 1 else 5
seam_lib2.T = TT
univ = set()
for line in open(table, encoding="utf-8"):
    left, right = line.split(":")
    flds = left.split()
    ga, hq, gq, let, off, K, tag = flds[:7]
    wide = int(flds[7]) if len(flds) > 7 else 0
    t, p_, f, u = map(int, right.split()[:4])
    if t > 0 and f == 0 and u == 0:
        univ.add((int(ga), int(hq), int(gq), let, int(off), wide))
letters = [l for l in range(6) if (MASK >> l) & 1]
rng = random.Random(seed)


def tight_cyc(w):
    n = len(w)
    for i in range(n):
        l, r = w[i], w[(i + 1) % n]
        if not (l % 3 <= r // 3 + 1 <= l % 3 + l // 3 + 1):
            return False
        r2 = w[(i + 2) % n]
        if l % 3 == 0 and r % 3 == 0 and l // 3 == r // 3 == r2 // 3:
            return False
    return True


def rand_word():
    while True:
        w = [rng.choice(letters) for _ in range(a)]
        if sum(l % 3 for l in w) == b and tight_cyc(w):
            return w


n = a + b; p = (b - TT) // 3; budget = (a * b + 4) // 3 - p * a
jobs = []; nouniv = 0
for it in range(count):
    let = rand_word()      # letters of R_0 .. R_(a-1), left to right
    found = 0
    for q in range(a):
        ga = let[(q - 1) % a] % 3; hq, gq = let[q] // 3 + 1, let[q] % 3
        rest = [(let[(q + m) % a] // 3 + 1, let[(q + m) % a] % 3) for m in range(1, a - 1)]
        ha = let[(q - 1) % a] // 3 + 1
        for off in range(TT):
            reg = seam_lib2.closing_region(ga, hq, gq, rest, off, maxK=MAXK, ha=ha)
            if reg is None or reg["K"] + GUARD + 2 > a:
                continue
            key = (ga, hq, gq, "".join(str(let[(q + m) % a]) for m in range(1, reg["K"] + GUARD + 1)), off, 1 if reg["wide"] else 0)
            if key in univ:
                jobs.append((tuple(let), q, off, 1 if reg["wide"] else 0)); found += 1
    if not found:
        nouniv += 1


def check(job):
    let, q, off, wide = job
    w = [(let[a - 1 - k] // 3 + 1, let[a - 1 - k] % 3) for k in range(a)]
    seq, disp = nsd["ring_disp"](w)
    arr = [(x + disp[x]) % n for x in range(n)]
    Rpos = [x for x in range(n) if seq[x] == "R"]; Lpos = [x for x in range(n) if seq[x] == "L"]
    first = min(range(b), key=lambda m: (Lpos[m] - Rpos[q]) % n)
    pr = Rpos[q]; pl = Lpos[(first + off) % b]
    typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
    lefts = [x for x in range(n) if typ[x] == "L"]
    y = g["remainder"](n, arr, lefts, p)
    if y is None:
        return job, "noline"
    s = Rpos[(q - 1) % a]
    if not (typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L"):
        return job, "noline"
    bud = budget
    if wide:      # R_(q-1) jumps over the block once more: one move
        y = list(y)
        t0, t1, t2, t3 = y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n]
        y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n] = t1, t2, t3, t0
        bud = budget - 1
    base = (s + 3) % n if wide else (s + 4) % n
    rk = [(y[(base + i) % n] - base) % n for i in range(n)]
    if max(abs(rk[i] - i) for i in range(n)) >= n // 2:
        return job, "noline"
    try:
        out = subprocess.run([W + "segcost2.exe", "line", ",".join(map(str, rk)), str(bud)], capture_output=True, text=True, timeout=TL).stdout
    except subprocess.TimeoutExpired:
        return job, "timeout"
    M = int(out.split()[0].split("=")[1])
    return job, ("ok" if M >= 0 else "OVER")


cnt = {}
with ThreadPoolExecutor(max_workers=4) as ex:
    for job, r in ex.map(check, jobs):
        cnt[r] = cnt.get(r, 0) + 1
        if r in ("OVER", "noline") and cnt[r] <= 5:
            print("   %s: letters %s place %d offset %d wide %d" % (r, "".join(map(str, job[0])), job[1], job[2], job[3]), flush=True)
print("type (%d,%d), alphabet %d: rings %d (without a universal seam: %d), lines predicted within the budget %d: %s" % (a, b, MASK, count, nouniv, len(jobs), ", ".join("%s %d" % kv for kv in sorted(cnt.items()))))
