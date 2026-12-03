"""Inflation of a six-mark certificate from N to N + 6 (CL-SIX-MARK-CUT), mechanical check.
Insert three unmarked sites right after one F-site f and three right after one G-site g of the source row.
Each new triple is kept glued behind its owner.  Lifting a letter: the pivot passes the same old tokens; whenever
it passes an owner it also passes the owner's triple (jumps of three); when the owner is the pivot its triple
follows it token by token.  Check: both lifted rows are equal, equal to the two-interval form, and count the extra
turns.  usage: sixmark_inflate.py certificates.jsonl"""
import sys, json, collections
def rows(n, marks):
    r = (n - 6) // 2; src = []; c = 0
    for i in range(n):
        if i in marks: src.append("m%d" % marks.index(i))
        else: src.append("F" if c < r else "G"); c += 1
    return src
def swap(s): return s if s[0] == "m" else ("G" if s == "F" else "F")
def rot(A, i, d):
    n = len(A); s = [(i + k) % n for k in range(4)]; t = [A[x] for x in s]
    new = [t[1], t[2], t[3], t[0]] if d > 0 else [t[3], t[0], t[1], t[2]]
    for x, y in zip(s, new): A[x] = y
def lift(child, parent, word, glue):
    """child, parent: lists of token ids; glue: owner id -> list of three block ids (right behind the owner)"""
    C = list(child); A = list(parent); m = len(C); n = len(A); turns = 0
    for w in word:
        j = abs(w) - 1; idx = [(j + k) % m for k in range(4)]; t = [C[i] for i in idx]
        if w > 0:
            piv, last = t[0], t[3]; C[idx[0]], C[idx[1]], C[idx[2]], C[idx[3]] = t[1], t[2], t[3], t[0]
        else:
            piv, last = t[3], t[0]; C[idx[0]], C[idx[1]], C[idx[2]], C[idx[3]] = t[3], t[0], t[1], t[2]
        d = 1 if w > 0 else -1
        movers = [piv] + (glue[piv][::-1] if (piv in glue and d > 0) else (glue[piv] if piv in glue else []))
        # the pivot's own triple: for a right move the triple goes first, last token first; for a left move the
        # owner goes first and the triple follows in order
        order = (movers[1:] + [piv]) if d > 0 else ([piv] + movers[1:])
        # the stretch of old tokens to pass, with the triple of the last owner passed on a right move
        for mv in order:
            p = A.index(mv)
            # count tokens to pass: up to and including `last`, plus last's triple if moving right
            k = 0; q = p
            while True:
                q = (q + d) % n; k += 1
                if A[q] == last: break
                assert k < n
            if d > 0 and last in glue: k += 3
            if mv != piv and d > 0: pass
            assert k % 3 == 0, ("stretch not a multiple of three", k)
            for _ in range(k // 3):
                p = A.index(mv)
                rot(A, p if d > 0 else (p - 3) % n, d); turns += 1
        # glue check
        for o, b in glue.items():
            po = A.index(o)
            assert [A[(po + 1 + i) % n] for i in range(3)] == b, "triple left its owner"
    return A, turns
stat = collections.Counter(); bad = 0; total = 0; gapbest = {}; ncert = 0
for line in open(sys.argv[1], encoding="utf-8"):
    J = json.loads(line); n = J["n"]; marks = J["marks"]; U, V = J["source_word"], J["target_word"]; h = n // 2
    src = rows(n, marks)
    Fs = [i for i in range(n) if src[i] == "F"]; Gs = [i for i in range(n) if src[i] == "G"]
    ncert += 1
    def gap(i): return sum(1 for z in marks if z < i)
    for f in Fs:
        for g in Gs:
            total += 1; gk = (ncert, gap(f), gap(g))
            # ids: old source site i -> ("s", i); blocks ("bF", k), ("bG", k)
            sym = {("s", i): src[i] for i in range(n)}
            bF = [("bF", k) for k in range(3)]; bG = [("bG", k) for k in range(3)]
            for x in bF: sym[x] = "F"
            for x in bG: sym[x] = "G"
            src2 = []
            for i in range(n):
                src2.append(("s", i))
                if i == f: src2 += bF
                if i == g: src2 += bG
            n2 = n + 6; h2 = n2 // 2
            # the inflated placement must again have F on the first r + 3 unmarked sites
            unm = [sym[x] for x in src2 if sym[x][0] != "m"]
            assert unm == ["F"] * (len(unm) // 2) + ["G"] * (len(unm) // 2)
            glue = {("s", f): bF, ("s", g): bG}
            childU = [("s", i) for i in range(n)]
            childV = [("s", (j - h) % n) for j in range(n)]
            parV = [src2[(j - h2) % n2] for j in range(n2)]
            try:
                AU, tU = lift(childU, src2, U, glue)
                AV, tV = lift(childV, parV, V, glue)
            except AssertionError as e:
                bad += 1; stat["assert: %s" % (e.args[0] if isinstance(e.args[0], str) else e.args[0][0])] += 1; continue
            rowU = [sym[x] for x in AU]; rowV = [swap(sym[x]) for x in AV]
            ok = rowU == rowV
            # two-interval form: F's cyclically consecutive, G's cyclically consecutive
            def consecutive(row, c):
                pos = [i for i in range(n2) if row[i] == c]
                return sum(1 for i in pos if row[(i + 1) % n2] != c) == 1
            ok = ok and consecutive(rowU, "F") and consecutive(rowU, "G")
            extra = tU + tV - len(U) - len(V)
            if not ok: bad += 1; stat["rows differ or not two intervals"] += 1
            else:
                stat["extra %d" % extra] += 1; gapbest[gk] = min(gapbest.get(gk, 99), extra)
print("inflations tried %d, failures %d" % (total, bad))
for k, v in sorted(stat.items()): print("  %s: %d" % (k, v))

print("placements at N + 6 reached (certificate, F gap, G gap): %d; best extra per placement: %s" % (len(gapbest), sorted(collections.Counter(gapbest.values()).items())))
