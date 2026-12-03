"""CL-SIX-MARK-CUT (Codex, 2026-11-30): certificates for six fixed marks, arbitrary bijections between the two live
halves, followed by a half-turn.  n = 2r + 6.  Source row: marks named a..f at their sites, the first r unmarked
sites coloured F, the others G.  Target row: site i + n/2 holds the mark of source site i, or the opposite colour.
Certificate: words U (on the source row) and V (on the target row) reaching one common row in which F and G each
fill one cyclic interval; then |U| + |V| + 2 L_r <= B_n covers every pair of internal orders.
Candidate common rows: [marks X][F^r][marks Y][G^r] at every rotation, where the six marks in source order are cut
into a first part and a second part, and either part may be X.  For a row and a candidate, tokens of one colour are
matched in cyclic order (all shifts), displacements are taken in (-n/2, n/2] with both signs tried at n/2, the lift
with fewest affine inversions is kept and a word is searched depth-first with the bound 3 * turns >= inversions.
usage: sixmark.py n "z0,z1,..,z5" [slack=2] [out.json]"""
import sys, json, itertools
n = int(sys.argv[1]); marks = [int(x) for x in sys.argv[2].split(",")]
SL = int(sys.argv[3]) if len(sys.argv) > 3 else 2
OUT = sys.argv[4] if len(sys.argv) > 4 else None
r = (n - 6) // 2; h = n // 2
Bn = ((n * n) // 4 + 4) // 3; Lr = -(-(r * (r - 1) // 2 + 2) // 3); BUD = Bn - 2 * Lr
src = [None] * n; c = 0
for i in range(n):
    if i in marks: src[i] = "m%d" % marks.index(i)
    else: src[i] = "F" if c < r else "G"; c += 1
tgt = [None] * n
for i in range(n):
    s = src[i]; tgt[(i + h) % n] = s if s[0] == "m" else ("G" if s == "F" else "F")
FAST = bool(__import__('os').environ.get('SIXMARK_FAST'))
def travel(row, p):
    """cheap score: total cyclic travel of the marks from row to p"""
    posm = {x: i for i, x in enumerate(p) if x[0] == 'm'}
    return sum(min((posm[row[i]] - i) % n, (i - posm[row[i]]) % n) for i in range(n) if row[i][0] == 'm')
def lifts(row, p):
    """yield (deficit, T) for matchings of row to p; T = integer target of the token starting at each site"""
    best = None
    posm = {s: i for i, s in enumerate(p) if s[0] == "m"}
    pF = [i for i in range(n) if p[i] == "F"]; pG = [i for i in range(n) if p[i] == "G"]
    rF = [i for i in range(n) if row[i] == "F"]; rG = [i for i in range(n) if row[i] == "G"]
    rM = [i for i in range(n) if row[i][0] == "m"]
    pairs = [(kF, kG) for kF in range(r) for kG in range(r)]
    if FAST:
        # keep the three colour matchings with least total travel
        sc = []
        for kF in range(r):
            a_ = sum(min((pF[(j + kF) % r] - i) % n, (i - pF[(j + kF) % r]) % n) for j, i in enumerate(rF))
            sc.append((a_, kF))
        sc.sort(); bF = [k for _, k in sc[:2]]
        sc = []
        for kG in range(r):
            a_ = sum(min((pG[(j + kG) % r] - i) % n, (i - pG[(j + kG) % r]) % n) for j, i in enumerate(rG))
            sc.append((a_, kG))
        sc.sort(); bG = [k for _, k in sc[:2]]
        pairs = [(x, y) for x in bF for y in bG]
    for kF, kG in pairs:
        if True:
            t = {}
            for j, i in enumerate(rF): t[i] = pF[(j + kF) % r]
            for j, i in enumerate(rG): t[i] = pG[(j + kG) % r]
            for i in rM: t[i] = posm[row[i]]
            d = {}; amb = []
            for i in range(n):
                x = (t[i] - i) % n
                if x > h: x -= n
                d[i] = x
                if x == h: amb.append(i)
            if len(amb) > 8 and ALLL is None: amb = amb[:8]
            for signs in itertools.product((1, -1), repeat=len(amb)):
                for a_, s_ in zip(amb, signs): d[a_] = h * s_
                if sum(d.values()) != 0: continue
                T = [i + d[i] for i in range(n)]
                df = 0
                for a in range(n):
                    Ta = T[a]
                    for b in range(a + 1, n):
                        df += abs(-1 - (Ta - T[b]) // n)
                if ALLL is not None:
                    if -(-df // 3) <= BUD: ALLL.append((df, T))
                if best is None or df < best[0]: best = (df, T)
    return best
ALLL = None
def solve(T, df, budget, limit=int(__import__('os').environ.get('SIXMARK_LIMIT', '400000'))):
    P = list(range(n)); at = list(range(n)); path = []; nodes = [0]; failed = {}
    def term(a, b): return abs((P[a] - P[b]) // n - (T[a] - T[b]) // n)
    def dfs(rem, d):
        if 3 * rem < d: return False
        if d == 0: return True
        if rem == 0: return False
        nodes[0] += 1
        if nodes[0] > limit: return False
        key = tuple(P)
        if failed.get(key, -1) >= rem: return False
        cand = []
        for w in range(n):
            s = [w, (w + 1) % n, (w + 2) % n, (w + 3) % n]; t = [at[x] for x in s]
            for dr in (1, -1):
                piv = t[0] if dr > 0 else t[3]; passed = t[1:] if dr > 0 else t[:3]
                d2 = d
                for v in passed:
                    d2 += abs((P[piv] - P[v]) // n + dr - (T[piv] - T[v]) // n) - term(piv, v)
                if 3 * (rem - 1) >= d2: cand.append((d2, w, dr))
        cand.sort()
        for d2, w, dr in cand:
            s = [w, (w + 1) % n, (w + 2) % n, (w + 3) % n]; t = [at[x] for x in s]
            if dr > 0:
                at[s[0]], at[s[1]], at[s[2]], at[s[3]] = t[1], t[2], t[3], t[0]; P[t[0]] += 3; P[t[1]] -= 1; P[t[2]] -= 1; P[t[3]] -= 1
            else:
                at[s[0]], at[s[1]], at[s[2]], at[s[3]] = t[3], t[0], t[1], t[2]; P[t[3]] -= 3; P[t[0]] += 1; P[t[1]] += 1; P[t[2]] += 1
            path.append((w + 1) * dr)
            if dfs(rem - 1, d2): return True
            path.pop()
            at[s[0]], at[s[1]], at[s[2]], at[s[3]] = t
            if dr > 0: P[t[0]] -= 3; P[t[1]] += 1; P[t[2]] += 1; P[t[3]] += 1
            else: P[t[3]] += 3; P[t[0]] -= 1; P[t[1]] -= 1; P[t[2]] -= 1
            if nodes[0] > limit: return False
        failed[key] = rem
        return False
    for L in range(-(-df // 3), budget + 1):
        del path[:]; failed.clear(); nodes[0] = 0
        if dfs(L, df): return list(path)
        if nodes[0] > limit: LIMHIT[0] += 1
    return None
LIMHIT = [0]
def apply(row, word):
    a = list(row)
    for w in word:
        j = abs(w) - 1; s = [(j + k) % n for k in range(4)]; t = [a[x] for x in s]
        new = [t[1], t[2], t[3], t[0]] if w > 0 else [t[3], t[0], t[1], t[2]]
        for x, y in zip(s, new): a[x] = y
    return a
names = ["m%d" % k for k in range(6)]
cands = []
import os
if os.environ.get("SIXMARK_ALLPERM"):
    # every arrangement: an ordered tuple X in the first gap and an ordered tuple Y in the second
    splits = []
    for perm in itertools.permutations(names):
        for j in range(7): splits.append((list(perm[:j]), list(perm[j:])))
elif os.environ.get("SIXMARK_SUBSETS"):
    # wider family: any subset of the marks in the first gap; both parts keep, or reverse, their source order
    splits = []
    for bits in range(64):
        X0 = [names[k] for k in range(6) if bits >> k & 1]; Y0 = [names[k] for k in range(6) if not bits >> k & 1]
        for X1 in (X0, X0[::-1]):
            for Y1 in (Y0, Y0[::-1]):
                if (X1, Y1) not in splits: splits.append((X1, Y1))
else:
    splits = [((names[:j], names[j:]) if sw == 0 else (names[j:], names[:j])) for j in range(7) for sw in (0, 1)]
for X, Y in splits:
    if True:
        base = X + ["F"] * r + Y + ["G"] * r
        rots = list(range(n))
        if FAST:
            sc = sorted((travel(src, base[-q:] + base[:-q] if q else list(base)) + travel(tgt, base[-q:] + base[:-q] if q else list(base)), q) for q in range(n))
            rots = [q for _, q in sc[:3]]
        for rot in rots:
            p = base[-rot:] + base[:-rot] if rot else list(base)
            a = lifts(src, p); b = lifts(tgt, p)
            if a is None or b is None: continue
            lb = -(-a[0] // 3) + -(-b[0] // 3)
            if lb <= BUD: cands.append((lb, a[0] + b[0], p, a, b))
if os.environ.get("SIXMARK_ALLLIFTS"):
    # exhaustive over lifts: for every row, EVERY colour matching and sign choice whose counting bound fits the budget
    rows_seen = set(); found = None; nrows = 0; nl = 0; best_tot = None
    for X, Y in splits:
        base = X + ["F"] * r + Y + ["G"] * r
        for rot in range(n):
            p = base[-rot:] + base[:-rot] if rot else list(base)
            if tuple(p) in rows_seen: continue
            rows_seen.add(tuple(p))
            ALLL = []; lifts(src, p); LA = sorted(set((d_, tuple(T_)) for d_, T_ in ALLL))
            ALLL = []; lifts(tgt, p); LB = sorted(set((d_, tuple(T_)) for d_, T_ in ALLL))
            ALLL = None
            if not LA or not LB: continue
            if -(-LA[0][0] // 3) + -(-LB[0][0] // 3) > BUD: continue
            nrows += 1; capU = BUD - -(-LB[0][0] // 3); mU = None
            for d_, T_ in LA:
                if -(-d_ // 3) > (capU if mU is None else len(mU) - 1): break
                nl += 1; w_ = solve(list(T_), d_, capU if mU is None else len(mU) - 1)
                if w_ is not None: mU = w_
            if mU is None: continue
            capV = BUD - len(mU); mV = None
            for d_, T_ in LB:
                if -(-d_ // 3) > (capV if mV is None else len(mV) - 1): break
                nl += 1; w_ = solve(list(T_), d_, capV if mV is None else len(mV) - 1)
                if w_ is not None: mV = w_
            if mV is None: continue
            assert apply(src, mU) == p and apply(tgt, mV) == p
            found = (mU, mV, p); break
        if found: break
    print("ALL-LIFTS mode: n %d marks %s budget %d; rows within the counting bound %d, lifts searched %d, node-limit hits %d" % (n, marks, BUD, nrows, nl, LIMHIT[0]))
    if found:
        rec = {"n": n, "marks": marks, "source_word": found[0], "target_word": found[1]}
        print("certificate: %d + %d; row %s" % (len(found[0]), len(found[1]), " ".join(found[2]))); print(json.dumps(rec))
        if OUT: open(OUT, "a", encoding="utf-8").write(json.dumps(rec) + chr(10))
    else: print("NO certificate over all lifts of all rows of this family")
    sys.exit(0)
cands.sort(key=lambda x: (x[0], x[1]))
print("n %d marks %s: B_n %d, L_r %d, budget for |U| + |V| %d; candidate rows within the counting bound: %d" % (n, marks, Bn, Lr, BUD, len(cands)))
MULTI = int(__import__('os').environ.get('SIXMARK_MULTI', '0')); multi = []
best = None
for lb, tot, p, a, b in cands[:int(__import__('os').environ.get('SIXMARK_NC', '60'))]:
    U = solve(a[1], a[0], -(-a[0] // 3) + SL)
    if U is None: continue
    V = solve(b[1], b[0], min(-(-b[0] // 3) + SL, BUD - len(U)))
    if V is None: continue
    assert apply(src, U) == p and apply(tgt, V) == p
    if best is None or len(U) + len(V) < best[0]: best = (len(U) + len(V), U, V, p)
    if MULTI:
        if len(U) + len(V) <= BUD: multi.append((len(U) + len(V), U, V))
        if len(multi) >= MULTI: break
        continue
    if best[0] <= lb + 0: break
if best is None:
    print("node-limit hits (search levels cut short, so not exhaustive if > 0): %d" % LIMHIT[0])
    print("NO certificate found in this model (candidates tried: %d)" % min(int(__import__('os').environ.get('SIXMARK_NC', '60')), len(cands))); sys.exit(1)
print("certificate: |U| %d + |V| %d + 2 x %d = %d <= %d; common row %s" % (len(best[1]), len(best[2]), Lr, best[0] + 2 * Lr, Bn, " ".join(best[3])))
rec = {"n": n, "marks": marks, "source_word": best[1], "target_word": best[2]}
print(json.dumps(rec))
if OUT and not MULTI: open(OUT, "a", encoding="utf-8").write(json.dumps(rec) + "\n")
if OUT and MULTI:
    with open(OUT, "w", encoding="utf-8") as fo:
        for t_, U_, V_ in sorted(multi, key=lambda x: x[0]):
            fo.write(json.dumps({"n": n, "marks": marks, "source_word": U_, "target_word": V_}) + "\n")
    print("multi: %d certificates, costs %s" % (len(multi), sorted(x[0] for x in multi)))
