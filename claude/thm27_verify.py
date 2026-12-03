"""Check of the two seam tables of Theorem 27 (width 5, letters (1;1) and (2;1)) on real rings.

Round 0: thm27_seam_table.txt (plain seams, all functions).  Round 1: refine/seam_r1.txt (plain and wide seams, the
functions of the words whose windows all lie in refine/alive_0.txt).  For every necklace of needs with a right-movers:
  * if some place is good in round 0, the predicted line there is solved exactly;
  * otherwise all windows must lie in alive_0, and some place must be good in round 1 (except for the flat ring);
    the predicted line there is solved exactly.
The exact search is by monotone moves with the budget floor((a^2+4)/3) - a (a-5)/3 (one less for a wide line).
usage: thm27_verify.py a [seconds per line=60] [workers=6] [max necklaces=0 (all)] [seed=1]"""
import sys, subprocess, itertools, random
from concurrent.futures import ThreadPoolExecutor
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.path.insert(0, W)
import seam_lib4
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}
exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
a = int(sys.argv[1]); TL = int(sys.argv[2]) if len(sys.argv) > 2 else 60; NW = int(sys.argv[3]) if len(sys.argv) > 3 else 6
MAXN = int(sys.argv[4]) if len(sys.argv) > 4 else 0; SEED = int(sys.argv[5]) if len(sys.argv) > 5 else 1
assert a % 3 == 2
TT = 5; seam_lib4.T = TT; MAXK = 6; GUARD = 2
NSEAM = int(sys.argv[6]) if len(sys.argv) > 6 else 1
n = 2 * a; p = (a - TT) // 3; budget = (a * a + 4) // 3 - p * a


def load(table):
    univ = set()
    for line in open(table, encoding="utf-8"):
        left, right = line.split(":")
        flds = left.split()
        ga, hq, gq, let, off, K, tag = flds[:7]
        wide = int(flds[7]) if len(flds) > 7 else 0
        t, p_, f, u = map(int, right.split()[:4])
        if t > 0 and f == 0 and u == 0:
            univ.add((int(ga), int(hq), int(gq), let, int(off), wide))
    return univ


U0 = load(W + "thm27_seam_table.txt")
U1 = load(W + "refine/seam_r1.txt")
ALIVE0 = set(l.strip() for l in open(W + "refine/alive_0.txt", encoding="utf-8") if l.strip())


def good_seams(let, q, univ):
    """let = letters of R_0 .. R_(a-1) in ring order (digits); the universal seams at the place q"""
    out = []
    ga = let[(q - 1) % a] % 3; ha = let[(q - 1) % a] // 3 + 1
    hq, gq = let[q] // 3 + 1, let[q] % 3
    rest = [(let[(q + m) % a] // 3 + 1, let[(q + m) % a] % 3) for m in range(1, a - 1)]
    for off in range(TT):
        reg = seam_lib4.closing_region(ga, hq, gq, rest, off, maxK=MAXK, ha=ha)
        if reg is None or reg["K"] + GUARD + 3 > a:
            continue
        wide = 1 if reg["wide"] else 0
        key = (ga, hq, gq, "".join(str(let[(q + m) % a]) for m in range(1, reg["K"] + GUARD + 1)), off, wide)
        if key in univ:
            out.append((q, off, wide))
    return out


def solve(let, q, off, wide):
    w = [(let[a - 1 - k] // 3 + 1, let[a - 1 - k] % 3) for k in range(a)]
    seq, disp = nsd["ring_disp"](w)
    arr = [(x + disp[x]) % n for x in range(n)]
    Rpos = [x for x in range(n) if seq[x] == "R"]; Lpos = [x for x in range(n) if seq[x] == "L"]
    first = min(range(a), key=lambda m: (Lpos[m] - Rpos[q]) % n)
    pr = Rpos[q]; pl = Lpos[(first + off) % a]
    typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
    lefts = [x for x in range(n) if typ[x] == "L"]
    y = g["remainder"](n, arr, lefts, p)
    if y is None:
        return "noline"
    s = Rpos[(q - 1) % a]
    if not (typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L"):
        return "noline"
    bud = budget
    if wide:
        y = list(y)
        t0, t1, t2, t3 = y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n]
        y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n] = t1, t2, t3, t0
        bud = budget - 1
    base = (s + 3) % n if wide else (s + 4) % n
    rk = [(y[(base + i) % n] - base) % n for i in range(n)]
    if max(abs(rk[i] - i) for i in range(n)) >= n // 2:
        return "noline"
    try:
        out = subprocess.run([W + "segcost2.exe", "line", ",".join(map(str, rk)), str(bud)], capture_output=True, text=True, timeout=TL).stdout
    except subprocess.TimeoutExpired:
        return "timeout"
    M = int(out.split()[0].split("=")[1])
    return "ok" if M >= 0 else "OVER"


def necklaces():
    seen = set()
    for hs in itertools.product((1, 4), repeat=a):      # letters (1;1) = 1 and (2;1) = 4
        c = min(hs[k:] + hs[:k] for k in range(a))
        if c not in seen:
            seen.add(c)
            yield c


def check(let):
    r0 = [sm for q in range(a) for sm in good_seams(let, q, U0)]
    if r0:
        stage = 0; seams = r0
    else:
        wins = ["".join(str(let[(q - 1 + i) % a]) for i in range(10)) for q in range(a)]
        if not all(wn in ALIVE0 for wn in wins):
            return let, "NOT IN THE LIST", None
        seams = [sm for q in range(a) for sm in good_seams(let, q, U1)]
        stage = 1
        if not seams:
            return let, ("flat ring" if all(x == 1 for x in let) else "NO GOOD PLACE"), None
    res = {}
    for (q, off, wide) in seams[:NSEAM]:      # the first predicted seams
        r = solve(let, q, off, wide)
        res[r] = res.get(r, 0) + 1
    return let, "round %d" % stage, res


todo = list(necklaces())
if MAXN and len(todo) > MAXN:
    random.Random(SEED).shuffle(todo); todo = todo[:MAXN]
summary = {}; lines = {}
with ThreadPoolExecutor(max_workers=NW) as ex:
    for let, kind, res in ex.map(check, todo):
        summary[kind] = summary.get(kind, 0) + 1
        if res:
            for k, v in res.items():
                lines[(kind, k)] = lines.get((kind, k), 0) + v
            if "OVER" in res or "noline" in res:
                print("   problem:", "".join(map(str, let)), kind, res, flush=True)
        elif kind not in ("flat ring",):
            print("   problem:", "".join(map(str, let)), kind, flush=True)
print("a = %d, necklaces %d, budget of the line %d" % (a, len(todo), budget))
print("   necklaces by case:", sorted(summary.items()))
print("   predicted lines solved exactly:", sorted(lines.items()))
