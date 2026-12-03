W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "seam_verify3.py", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:100])
    s = s.replace(old, new)
rep("import seam_lib3 as seam_lib2\n", "import seam_lib4 as seam_lib2\n")
rep("seam_verify3: the same for both widths", "seam_verify4: with the wide seams of width 5 (seam_lib4, seamtest7).\nseam_verify3: the same for both widths")
rep("    ga, hq, gq, let, off, K, tag = left.split()\n    t, p_, f, u = map(int, right.split()[:4])\n    if t > 0 and f == 0 and u == 0:\n        univ.add((int(ga), int(hq), int(gq), let, int(off)))",
    "    flds = left.split()\n    ga, hq, gq, let, off, K, tag = flds[:7]\n    wide = int(flds[7]) if len(flds) > 7 else 0\n    t, p_, f, u = map(int, right.split()[:4])\n    if t > 0 and f == 0 and u == 0:\n        univ.add((int(ga), int(hq), int(gq), let, int(off), wide))")
rep("        if TT - (let[(q - 1) % a] // 3 + 1) > 3:\n            continue      # the row of the right-mover before the block must fit into the block\n", "        ha = let[(q - 1) % a] // 3 + 1\n")
rep("            reg = seam_lib2.closing_region(ga, hq, gq, rest, off, maxK=MAXK)\n", "            reg = seam_lib2.closing_region(ga, hq, gq, rest, off, maxK=MAXK, ha=ha)\n")
rep("            key = (ga, hq, gq, \"\".join(str(let[(q + m) % a]) for m in range(1, reg[\"K\"] + GUARD + 1)), off)\n            if key in univ:\n                jobs.append((tuple(let), q, off)); found += 1",
    "            key = (ga, hq, gq, \"\".join(str(let[(q + m) % a]) for m in range(1, reg[\"K\"] + GUARD + 1)), off, 1 if reg[\"wide\"] else 0)\n            if key in univ:\n                jobs.append((tuple(let), q, off, 1 if reg[\"wide\"] else 0)); found += 1")
rep("    let, q, off = job\n", "    let, q, off, wide = job\n")
rep("    base = (s + 4) % n\n", "    bud = budget\n    if wide:      # R_(q-1) jumps over the block once more: one move\n        y = list(y)\n        t0, t1, t2, t3 = y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n]\n        y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n] = t1, t2, t3, t0\n        bud = budget - 1\n    base = (s + 3) % n if wide else (s + 4) % n\n")
rep("\",\".join(map(str, rk)), str(budget)]", "\",\".join(map(str, rk)), str(bud)]")
rep("            print(\"   %s: letters %s place %d offset %d\" % (r, \"\".join(map(str, job[0])), job[1], job[2]), flush=True)", "            print(\"   %s: letters %s place %d offset %d wide %d\" % (r, \"\".join(map(str, job[0])), job[1], job[2], job[3]), flush=True)")
open(W + "seam_verify4.py", "w", encoding="utf-8").write(s)
print("written seam_verify4.py")
