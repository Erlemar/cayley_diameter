W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thm27_verify.py", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:90])
    s = s.replace(old, new)
i0 = s.index('"""'); i1 = s.index('"""', i0 + 3) + 3
doc = ('"""Check of the seam tables of a two-round covering on real rings (any alphabet, width 4 or 5).\n'
       'Random tight rings of type (a, b) over the alphabet: a place that is good in round 0 (table0), or, when all windows\n'
       'lie in the list, a place good in round 1 (table1); the predicted line is solved exactly by monotone moves within\n'
       'the budget floor((ab+4)/3) - a (b-T)/3.\n'
       'usage: thm_verify.py table0 table1 windows0 mask a b count seed [seconds=60] [workers=6] [seams per ring=1]"""')
s = s[:i0] + doc + s[i1:]
rep("a = int(sys.argv[1]); TL = int(sys.argv[2]) if len(sys.argv) > 2 else 60; NW = int(sys.argv[3]) if len(sys.argv) > 3 else 6\nMAXN = int(sys.argv[4]) if len(sys.argv) > 4 else 0; SEED = int(sys.argv[5]) if len(sys.argv) > 5 else 1\nassert a % 3 == 2\nTT = 5; seam_lib4.T = TT; MAXK = 6; GUARD = 2\nNSEAM = int(sys.argv[6]) if len(sys.argv) > 6 else 1\nn = 2 * a; p = (a - TT) // 3; budget = (a * a + 4) // 3 - p * a\n",
    "T0FILE, T1FILE, W0FILE = sys.argv[1], sys.argv[2], sys.argv[3]\nMASK = int(sys.argv[4]); a = int(sys.argv[5]); b = int(sys.argv[6]); COUNT = int(sys.argv[7]); SEED = int(sys.argv[8])\nTL = int(sys.argv[9]) if len(sys.argv) > 9 else 60; NW = int(sys.argv[10]) if len(sys.argv) > 10 else 6\nNSEAM = int(sys.argv[11]) if len(sys.argv) > 11 else 1\nassert b % 3 in (1, 2)\nTT = 4 if b % 3 == 1 else 5; seam_lib4.T = TT; MAXK = 6; GUARD = 2\nn = a + b; p = (b - TT) // 3; budget = (a * b + 4) // 3 - p * a\n")
rep("U0 = load(W + \"thm27_seam_table.txt\")\nU1 = load(W + \"refine/seam_r1.txt\")\nALIVE0 = set(l.strip() for l in open(W + \"refine/alive_0.txt\", encoding=\"utf-8\") if l.strip())\n",
    "U0 = load(T0FILE)\nU1 = load(T1FILE)\nALIVE0 = set(l.strip() for l in open(W0FILE, encoding=\"utf-8\") if l.strip())\n")
rep("    first = min(range(a), key=lambda m: (Lpos[m] - Rpos[q]) % n)\n    pr = Rpos[q]; pl = Lpos[(first + off) % a]\n", "    first = min(range(b), key=lambda m: (Lpos[m] - Rpos[q]) % n)\n    pr = Rpos[q]; pl = Lpos[(first + off) % b]\n")
i0 = s.index("def necklaces():"); i1 = s.index("def check(let):")
gen = '''def tight_cyc(w):
    for i in range(a):
        l, r = w[i], w[(i + 1) % a]
        if not (l % 3 <= r // 3 + 1 <= l % 3 + l // 3 + 1):
            return False
        r2 = w[(i + 2) % a]
        if l % 3 == 0 and r % 3 == 0 and l // 3 == r // 3 == r2 // 3:
            return False
    return True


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


'''
s = s[:i0] + gen + s[i1:]
rep("            return let, (\"flat ring\" if all(x == 1 for x in let) else \"NO GOOD PLACE\"), None\n", "            return let, \"NO GOOD PLACE\", None\n")
rep("todo = list(necklaces())\nif MAXN and len(todo) > MAXN:\n    random.Random(SEED).shuffle(todo); todo = todo[:MAXN]\n", "todo = list(necklaces())\n")
rep("print(\"a = %d, necklaces %d, budget of the line %d\" % (a, len(todo), budget))", "print(\"type (%d,%d), alphabet %d, width %d: rings %d, budget of the line %d\" % (a, b, MASK, TT, len(todo), budget))")
open(W + "thm_verify.py", "w", encoding="utf-8").write(s)
print("written thm_verify.py")
