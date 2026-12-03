"""Inflate every six-mark certificate from N to N + 6 in every way and keep the cheapest lift per new placement.
Rule (entry 41): three new unmarked sites right behind one F-site f and three right behind one G-site g; each new
triple stays glued behind its owner; a pivot that passes an owner also passes its triple; when an owner is the
pivot its triple follows.  The lifted words are recorded and written as certificates at N + 6.
usage: sixmark_inflate_all.py certificates_N.jsonl out_certificates.jsonl out_table.tsv"""
import sys, json, collections
def rows(n, marks):
    r = (n - 6) // 2; src = []; c = 0
    ms = set(marks)
    for i in range(n):
        if i in ms: src.append("m%d" % marks.index(i))
        else: src.append("F" if c < r else "G"); c += 1
    return src
def swap(s): return s if s[0] == "m" else ("G" if s == "F" else "F")
def lift(child, parent, word, glue):
    C = list(child); A = list(parent); m = len(C); n = len(A); out = []
    for w in word:
        j = abs(w) - 1; idx = [(j + k) % m for k in range(4)]; t = [C[i] for i in idx]
        if w > 0:
            piv, last = t[0], t[3]; C[idx[0]], C[idx[1]], C[idx[2]], C[idx[3]] = t[1], t[2], t[3], t[0]
        else:
            piv, last = t[3], t[0]; C[idx[0]], C[idx[1]], C[idx[2]], C[idx[3]] = t[3], t[0], t[1], t[2]
        d = 1 if w > 0 else -1
        if piv in glue: order = (glue[piv][::-1] + [piv]) if d > 0 else ([piv] + glue[piv])
        else: order = [piv]
        for mv in order:
            p = A.index(mv); k = 0; q = p
            while True:
                q = (q + d) % n; k += 1
                if A[q] == last: break
                if k > n: return None
            if d > 0 and last in glue: k += 3
            if k % 3: return None
            for _ in range(k // 3):
                p = A.index(mv)
                if d > 0:
                    s = [(p + i) % n for i in range(4)]; x = [A[i] for i in s]
                    A[s[0]], A[s[1]], A[s[2]], A[s[3]] = x[1], x[2], x[3], x[0]; out.append(p + 1)
                else:
                    b = (p - 3) % n; s = [(b + i) % n for i in range(4)]; x = [A[i] for i in s]
                    A[s[0]], A[s[1]], A[s[2]], A[s[3]] = x[3], x[0], x[1], x[2]; out.append(-(b + 1))
        for o, bl in glue.items():
            po = A.index(o)
            if [A[(po + 1 + i) % n] for i in range(3)] != bl: return None
    return A, out
best = {}; parents = collections.defaultdict(list); tried = 0; invalid = 0
for ci, line in enumerate(open(sys.argv[1], encoding="utf-8")):
    J = json.loads(line); n = J["n"]; marks = J["marks"]; U, V = J["source_word"], J["target_word"]; h = n // 2
    src = rows(n, marks); base = len(U) + len(V)
    Fs = [i for i in range(n) if src[i] == "F"]; Gs = [i for i in range(n) if src[i] == "G"]
    n2 = n + 6; h2 = n2 // 2
    for f in Fs:
        for g in Gs:
            tried += 1
            sym = {("s", i): src[i] for i in range(n)}
            bF = [("bF", k) for k in range(3)]; bG = [("bG", k) for k in range(3)]
            for x in bF: sym[x] = "F"
            for x in bG: sym[x] = "G"
            src2 = []
            for i in range(n):
                src2.append(("s", i))
                if i == f: src2 += bF
                if i == g: src2 += bG
            glue = {("s", f): bF, ("s", g): bG}
            childU = [("s", i) for i in range(n)]; childV = [("s", (j - h) % n) for j in range(n)]
            parV = [src2[(j - h2) % n2] for j in range(n2)]
            a = lift(childU, src2, U, glue); b = lift(childV, parV, V, glue)
            if a is None or b is None: invalid += 1; continue
            rowU = [sym[x] for x in a[0]]; rowV = [swap(sym[x]) for x in b[0]]
            def one_interval(row, c):
                return sum(1 for i in range(n2) if row[i] == c and row[(i + 1) % n2] != c) == 1
            if rowU != rowV or not one_interval(rowU, "F") or not one_interval(rowU, "G"): invalid += 1; continue
            m2 = tuple(i for i, x in enumerate(src2) if sym[x][0] == "m")
            tot = len(a[1]) + len(b[1])
            parents[m2].append((ci, tot - base))
            if m2 not in best or tot < best[m2][0]: best[m2] = (tot, a[1], b[1], ci, f, g, base)
r2 = (n2 - 6) // 2; B2 = ((n2 * n2) // 4 + 4) // 3; L2 = -(-(r2 * (r2 - 1) // 2 + 2) // 3); BUD = B2 - 2 * L2
with open(sys.argv[2], "w", encoding="utf-8") as fo, open(sys.argv[3], "w", encoding="utf-8") as ft:
    ft.write("marks\tbest_total\tbudget\tparents\tparents_within_budget\tbest_extra\n")
    for m2 in sorted(best):
        tot, U2, V2, ci, f, g, base = best[m2]
        ps = parents[m2]; cps = set(c for c, e in ps)
        okp = set(c for c, e in ps if False)
        # a parent "works" if one of its lifts for this placement is within the budget
        tots = collections.defaultdict(lambda: 10 ** 9)
        ft.write("%s\t%d\t%d\t%d\t%s\t%d\n" % (",".join(map(str, m2)), tot, BUD, len(cps), "", tot - base))
        if tot <= BUD:
            fo.write(json.dumps({"n": n2, "marks": list(m2), "source_word": U2, "target_word": V2, "parent_case": ci, "f": f, "g": g, "parent_cost": base}) + "\n")
hist = collections.Counter(min(999, v[0] - BUD) for v in best.values())
print("lifts tried %d, invalid %d, placements at N + 6 reached %d, budget %d" % (tried, invalid, len(best), BUD))
print("best total minus budget : placements: %s" % sorted(hist.items()))
print("within budget: %d" % sum(c for k, c in hist.items() if k <= 0))
