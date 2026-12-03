"""Check of the lap strategy written by lapcert3 (file of S and T lines), independent of the C++ model code.

1. Model level: every answer of the table is re-derived with a Python copy of the rules of lapn_core.h (each step
   of the listed path must be a legal move, the final ADD must give the listed next state), and every state has
   an answer for every tight letter.
2. Real tokens: random tight rings that start with the seed word.  The strategy is played letter by letter on the
   real lift (lapc.Lift): every jump is checked there (it must lower the length by 3 or by 1), every token that
   the strategy drops must have a real code divisible by 3 at that moment, and the number of moves of type -1
   must stay within (CINIT + sum of the skips read) / 2.  The lap is not finished (that is a different question);
   at the end all tokens outside the list must have codes divisible by 3.

usage: strat_replay.py stratfile rings minlen maxlen seed
"""
import random
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc
import lapreal as lr

stratfile = sys.argv[1]; NR = int(sys.argv[2]); LO = int(sys.argv[3]); HI = int(sys.argv[4]); rng = random.Random(int(sys.argv[5]))
PAR = None; SEEDW = None; SEEDSTEPS = []; S = {}; T = {}
for line in open(stratfile, encoding="utf-8"):
    p = line.split()
    if not p:
        continue
    if p[0] == "PARAM":
        PAR = list(map(int, p[1:]))
    elif p[0] == "SEED":
        SEEDW = p[1]; seedlh = int(p[2]); seedstart = bytes.fromhex(p[3])
    elif p[0] == "I" and line.startswith("  "):
        SEEDSTEPS.append(("I", bytes.fromhex(p[1])))
    elif p[0].startswith("A") and line.startswith("  "):
        SEEDSTEPS.append(("A", int(p[0][1:]), int(p[1]), bytes.fromhex(p[2])))
    elif p[0] == "S":
        S[int(p[1])] = (int(p[2]), bytes.fromhex(p[3]))
    elif p[0] == "T":
        T[(int(p[1]), int(p[2]))] = (int(p[3]), int(p[4]), [bytes.fromhex(x) for x in p[5:]])
BMOD, KMOV, LEFT, LMAX, MCAP, RSTR, SMAX, CMAX, CINIT = PAR


def isbig(t): return t >= 16
def bcm(t): return (t - 16) >> 3
def brank(t): return (t - 16) & 7
def mkbig(cm, rank): return 16 + (cm % 3) * 8 + rank
def div3(t): return (t % 3 == 0) if not isbig(t) else bcm(t) == 0
def last(m, pk, tz, cr): return m | (pk << 2) | (tz << 3) | (cr << 5)


def larger(x, y):
    if isbig(x):
        return True if not isbig(y) else brank(x) > brank(y)
    if isbig(y):
        return False
    return x > y


def dec1(t):
    if isbig(t):
        return mkbig(bcm(t) + 2, brank(t))
    return None if t == 0 else t - 1


def inc1(t):
    if isbig(t):
        return mkbig(bcm(t) + 1, brank(t))
    return None if t >= SMAX else t + 1


def moves(c):
    """all internal moves: list of (label, new configuration)"""
    out = []
    L = len(c) - 1; lb = c[L]; m = lb & 3; pk = (lb >> 2) & 1; tz = (lb >> 3) & 3; cr = (lb >> 5) & 7
    tok = list(c[:L])
    if L > 0 and div3(tok[-1]):
        t = tok[-1]
        ntz = tz + 1 if t == 0 else 0; npk = pk
        if ntz >= 3:
            npk = 1; ntz = 0
        if npk:
            ntz = 0
        d = tok[:-1]
        if isbig(t):
            r = brank(t)
            d = [mkbig(bcm(x), brank(x) - 1) if isbig(x) and brank(x) > r else x for x in d]
        out.append((("DROP",), bytes(d + [last(m, npk, ntz, cr)])))
    for p in range(L - 3):
        tk = tok[p:p + 4]
        if (isbig(tk[0]) if RSTR else tk[0] != 0):
            u = tk[0]; w = [tk[1], tk[2], tk[3]]; d = 0; asc = -1; legal = True
            for i in range(3):
                if larger(u, w[i]):
                    u = dec1(u); d -= 1
                    if u is None:
                        legal = False; break
                else:
                    w[i] = inc1(w[i]); d += 1; asc = i
                    if w[i] is None:
                        legal = False; break
            ok = legal and (d == -3 or (d == -1 and isbig(tk[0]) and isbig(tk[1 + asc]) and cr >= 2))
            if ok:
                nt = tok[:p] + [w[0], w[1], w[2], u] + tok[p + 4:]
                out.append((("RJUMP", p), bytes(nt + [last(m, pk, tz, cr - 2 if d == -1 else cr)])))
        if LEFT and (not RSTR or tk[3] == 0) and (RSTR < 2 or (isbig(tk[0]) and isbig(tk[2]))):
            v = tk[3]; w = [tk[2], tk[1], tk[0]]; d = 0; desc = [False] * 3; legal = True
            for i in range(3):
                if larger(w[i], v):
                    w[i] = dec1(w[i]); d -= 1; desc[i] = True
                    if w[i] is None:
                        legal = False; break
                else:
                    v = inc1(v); d += 1
                    if v is None:
                        legal = False; break
            ok = False
            if legal:
                if d == -3:
                    ok = RSTR < 2 or tk[1] != 0
                elif d == -1:
                    ok = (RSTR < 2 or tk[1] == 0) and cr >= 2 and all((not desc[i]) or isbig(tk[2 - i]) for i in range(3))
            if ok:
                nt = tok[:p] + [v, w[2], w[1], w[0]] + tok[p + 4:]
                out.append((("LJUMP", p), bytes(nt + [last(m, pk, tz, cr - 2 if d == -1 else cr)])))
    for i in range(L - 2):
        if tok[i] == 0 and tok[i + 1] == 0 and tok[i + 2] == 0:
            if all(isbig(x) for x in tok[:i]):
                nt = tok[:i] + tok[i + 3:]
                out.append((("DUMP", i), bytes(nt + [last(m, 1, 0, cr)])))
                if m < MCAP:
                    out.append((("STORE", i), bytes(nt + [last(m + 1, pk, tz, cr)])))
            break
        if not isbig(tok[i]) and tok[i] != 0:
            break
    return out


def add_letter(c, h, g, j):
    L = len(c) - 1; lb = c[L]; m = lb & 3
    if j > m:
        return None
    tok = list(c[:L])
    if sum(1 for x in tok if isbig(x)) >= KMOV or 1 + g + 3 * j + L > LMAX:
        return None
    cr2 = min(CMAX, ((lb >> 5) & 7) + h)
    nt = [mkbig(BMOD - h, 0)] + [0] * (g + 3 * j) + [mkbig(bcm(x), brank(x) + 1) if isbig(x) else x for x in tok]
    return bytes(nt + [last(m - j, (lb >> 2) & 1, (lb >> 3) & 3, cr2)])


def label_path(c0, path):
    """labels of the internal moves c0 -> path[0] -> path[1] ..."""
    labs = []; c = c0
    for nxt in path:
        found = None
        for lab, d in moves(c):
            if d == nxt:
                found = lab; break
        if found is None:
            raise AssertionError("step is not a legal move: %s -> %s" % (c.hex(), nxt.hex()))
        labs.append(found); c = nxt
    return labs, c


H = [1, 1, 1, 2, 2, 2]; G = [0, 1, 2, 0, 1, 2]
def tight(lh, c): return G[c] <= lh <= G[c] + H[c]

# ---- 1. the table at model level
PLAN = {}
for (v, letter), (t, j, path) in T.items():
    labs, c = label_path(S[v][1], path)
    d = add_letter(c, H[letter], G[letter], j)
    if d != S[t][1] or S[t][0] != H[letter]:
        raise AssertionError("answer does not lead to the listed state: state %d letter %d" % (v, letter))
    PLAN[(v, letter)] = (t, j, labs)
missing = 0
for v, (lh, c) in S.items():
    for letter in range(6):
        if tight(lh, letter) and (v, letter) not in T:
            missing += 1
if missing:
    raise AssertionError("%d missing answers" % missing)
print("table: %d states, %d answers, every step is a legal move of the model, no answer missing" % (len(S), len(T)))
# the seed run
c = seedstart; seedops = []
for st in SEEDSTEPS:
    if st[0] == "I":
        labs, c = label_path(c, [st[1]]); seedops.append(("I", labs[0]))
    else:
        d = add_letter(c, H[st[1]], G[st[1]], st[2])
        if d != st[3]:
            raise AssertionError("seed run: ADD does not give the listed configuration")
        c = d; seedops.append(("A", st[1], st[2]))
if c != S[0][1]:
    raise AssertionError("seed run does not end in state 0")


# ---- 2. real tokens
class Run:
    def __init__(self, hs, gz):
        a = len(hs)
        hh = [hs[a - 1 - r] for r in range(a)]; gg = [gz[a - 1 - r] for r in range(a)]
        R0 = lr.Real(hh, gg)
        cut = R0.carpos[a - 1] + gg[a - 1]
        self.R = lapc.Lift(list(R0.t)); self.n = self.R.n
        self.front = cut + 1; self.m = 0; self.nd = 0; self.L = 0; self.inlist = []

    def base(self):
        return self.front + 3 * (self.nd + self.m)

    def add(self, h, g, j):
        for _ in range(g):
            pos = self.front - 1
            if self.R.code(pos) != 0:
                raise AssertionError("a gap token is not a zero")
            self.front -= 1; self.L += 1
        pos = self.front - 1
        if self.R.code(pos) == 0:
            raise AssertionError("the right-mover has code 0")
        for _ in range(self.nd + self.m - j):
            self.R.jump_right(pos); pos += 3
        self.front -= 1; self.m -= j; self.L += 1 + 3 * j

    def move(self, lab):
        if lab[0] == "RJUMP":
            self.R.jump_right(self.base() + lab[1])
        elif lab[0] == "LJUMP":
            self.R.jump_left(self.base() + lab[1])
        elif lab[0] in ("STORE", "DUMP"):
            for q in range(lab[1] - 1, -1, -1):
                self.R.jump_right(self.base() + q)
            self.L -= 3
            if lab[0] == "STORE":
                self.m += 1
            else:
                self.nd += 1
        elif lab[0] == "DROP":
            pos = self.base() + self.L - 1
            if self.R.code(pos) % 3 != 0:
                raise AssertionError("a dropped token has a code that is not divisible by 3")
            self.L -= 1


def random_ring(a):
    seedl = [int(ch) for ch in SEEDW]
    while True:
        w = list(seedl)
        while len(w) < a:
            c = rng.randrange(6)
            if tight(H[w[-1]], c):
                w.append(c)
        if tight(H[w[-1]], w[0]) and sum(G[c] for c in w) % 3 == BMOD and sum(G[c] for c in w) >= 24:
            return w


tot_letters = 0; tot_moves = 0; worst = 0
for it in range(NR):
    a = rng.randint(LO, HI); w = random_ring(a)
    hs = [H[c] for c in w]; gz = [G[c] for c in w]
    run = Run(hs, gz)
    credit_in = CINIT; k = 0
    # seed run
    for op in seedops:
        if op[0] == "I":
            run.move(op[1])
        else:
            run.add(H[op[1]], G[op[1]], op[2]); credit_in += H[op[1]]; k += 1
    v = 0
    while k < a:
        letter = w[k]
        t, j, labs = PLAN[(v, letter)]
        for lab in labs:
            run.move(lab)
        run.add(H[letter], G[letter], j); credit_in += H[letter]; k += 1; v = t
        if 2 * run.R.minus1 > credit_in:
            raise AssertionError("budget exceeded")
    # all tokens outside the list: codes divisible by 3
    lo = run.base(); inl = set((lo + i) % run.n for i in range(run.L))
    for p in range(run.n):
        if p not in inl and run.R.code(p) % 3 != 0:
            raise AssertionError("a token outside the list has a code that is not divisible by 3")
    tot_letters += a; tot_moves += run.R.moves; worst = max(worst, 2 * run.R.minus1 - (credit_in - CINIT))
print("real tokens: %d rings with %d to %d right-movers, %d letters played, %d moves; every jump legal, every dropped token divisible by 3, budget kept (largest waste minus skips read: %d, allowed %d)" % (NR, LO, HI, tot_letters, tot_moves, worst, CINIT))
