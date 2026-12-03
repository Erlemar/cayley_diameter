"""Check of the seam tables of a two-round covering on real rings (any alphabet, width 4 or 5).
Random tight rings of type (a, b) over the alphabet: a place that is good in round 0 (table0), or, when all windows
lie in the list, a place good in round 1 (table1); the predicted line is solved exactly by monotone moves within
the budget floor((ab+4)/3) - a (b-T)/3.
usage: thm_verify.py table0 table1 windows0 mask a b count seed [seconds=60] [workers=6] [seams per ring=1]"""
import sys, subprocess, itertools, random
from concurrent.futures import ThreadPoolExecutor
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.path.insert(0, W)
import seam_lib4
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}
exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
T0FILE, T1FILE, W0FILE = sys.argv[1], sys.argv[2], sys.argv[3]
MASK = int(sys.argv[4]); a = int(sys.argv[5]); b = int(sys.argv[6]); COUNT = int(sys.argv[7]); SEED = int(sys.argv[8])
TL = int(sys.argv[9]) if len(sys.argv) > 9 else 60; NW = int(sys.argv[10]) if len(sys.argv) > 10 else 6
NSEAM = int(sys.argv[11]) if len(sys.argv) > 11 else 1
assert b % 3 in (1, 2)
TT = 4 if b % 3 == 1 else 5; seam_lib4.T = TT; MAXK = 6; GUARD = 2
import os as _os
BONUS = int(_os.environ.get("THM_BONUS", "0"))      # table0 was made with SEAM_BONUS; needs floor((a-b)^2/4) >= BONUS
GWV = int(_os.environ.get("THM_GW", "0"))      # table0 was made with SEAM_GW (gap credit): the line may cost BONUS + GW (b - a) more
assert (a - b) ** 2 // 4 >= BONUS + GWV * (b - a), "this bonus is not sound for the type"
n = a + b; p = (b - TT) // 3; budget = (a * b + 4 + BONUS + GWV * (b - a)) // 3 - p * a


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


U0 = load(T0FILE)
U1 = load(T1FILE)
ALIVE0 = set(l.strip() for l in open(W0FILE, encoding="utf-8") if l.strip())


import os
GUARD0 = int(os.environ.get("THM_GUARD0", "2"))      # guard rows of the seams of table0 (0 for tables of seamtest3c)


def good_seams(let, q, univ, GUARD=2):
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
    first = min(range(b), key=lambda m: (Lpos[m] - Rpos[q]) % n)
    pr = Rpos[q]; pl = Lpos[(first + off) % b]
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


def tight_cyc(w):
    for i in range(a):
        l, r = w[i], w[(i + 1) % a]
        if not (l % 3 <= r // 3 + 1 <= l % 3 + l // 3 + 1):
            return False
        r2 = w[(i + 2) % a]
        if l % 3 == 0 and r % 3 == 0 and l // 3 == r // 3 == r2 // 3:
            return False
    return True


def lang_rings():
    """all cyclic words of a letters whose windows of 10 letters all lie in the list (up to rotation), with b left-movers"""
    import os
    wins = sorted(ALIVE0); out = set()
    succ = {}
    for w in wins:
        succ.setdefault(w[:9], []).append(w[9])
    def rec(word):
        if len(out) >= COUNT:
            return
        if len(word) == a:
            cyc = word + word[:9]
            if all(cyc[i:i + 10] in ALIVE0 for i in range(a)) and sum(int(ch) % 3 for ch in word) == b:
                out.add(min(word[k:] + word[:k] for k in range(a)))
            return
        for ch in succ.get(word[-9:], []):
            rec(word + ch)
    for w in wins:
        rec(w)
    return [tuple(int(ch) for ch in w) for w in sorted(out)]


def necklaces():
    letters = [l for l in range(6) if (MASK >> l) & 1]
    rng = random.Random(SEED)
    out = []; tries = 0
    while len(out) < COUNT and tries < 2000000:
        tries += 1
        w = tuple(rng.choice(letters) for _ in range(a))
        if sum(l % 3 for l in w) == b and tight_cyc(w):
            out.append(w)
    return out


def all_seams(let, q):
    out = []
    ga = let[(q - 1) % a] % 3; ha = let[(q - 1) % a] // 3 + 1
    hq, gq = let[q] // 3 + 1, let[q] % 3
    rest = [(let[(q + m) % a] // 3 + 1, let[(q + m) % a] % 3) for m in range(1, a - 1)]
    for off in range(TT):
        reg = seam_lib4.closing_region(ga, hq, gq, rest, off, maxK=MAXK, ha=ha)
        if reg is None or reg["K"] + 2 + 3 > a:
            continue
        out.append((q, off, 1 if reg["wide"] else 0))
    return out


def check(let):
    if os.environ.get("THM_BRUTE"):      # no tables: try the places one after the other until a line is within the budget
        tried = 0; res = {}
        for q in range(a):
            for (q_, off, wide) in all_seams(let, q):
                r = solve(let, q_, off, wide); res[r] = res.get(r, 0) + 1; tried += 1
                if r == "ok":
                    return let, "some place within the budget", {"ok": 1}
                if tried >= int(os.environ.get("THM_BRUTE")):
                    break
            if tried >= int(os.environ.get("THM_BRUTE")):
                break
        return let, "NO PLACE FOUND in %d tries %s" % (tried, sorted(res.items())), None
    r0 = [sm for q in range(a) for sm in good_seams(let, q, U0, GUARD0)]
    if r0:
        stage = 0; seams = r0
    else:
        wins = ["".join(str(let[(q - 1 + i) % a]) for i in range(10)) for q in range(a)]
        if not all(wn in ALIVE0 for wn in wins):
            return let, "NOT IN THE LIST", None
        seams = [sm for q in range(a) for sm in good_seams(let, q, U1)]
        stage = 1
        if not seams:
            return let, "NO GOOD PLACE", None
    res = {}
    for (q, off, wide) in seams[:NSEAM]:      # the first predicted seams
        r = solve(let, q, off, wide)
        res[r] = res.get(r, 0) + 1
    return let, "round %d" % stage, res


import os
todo = lang_rings() if os.environ.get("THM_LANG") else list(necklaces())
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
print("type (%d,%d), alphabet %d, width %d: rings %d, budget of the line %d" % (a, b, MASK, TT, len(todo), budget))
print("   necklaces by case:", sorted(summary.items()))
print("   predicted lines solved exactly:", sorted(lines.items()))
