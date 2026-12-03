W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "seam_lib3.py", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:100])
    s = s.replace(old, new)
rep('"""seam_lib3: seam_lib2 for both widths.', '"""seam_lib4: seam_lib3 with the WIDE variant for width 5: when the right-mover R_(q-1) before the block has need 1,\nits row has 4 cells and the block only 3 tokens.  Then R_(q-1) jumps over the block once more (one extra move), stands\nnext to R_(q+1) and joins the closing part as a first row with one cell and no own left-mover; the line is cut\nbefore it, and the last ordinary row is R_(q-2).  closing_region(..., ha=h_(q-1)) returns "wide": True in this case.\nseam_lib3: seam_lib2 for both widths.')
rep("def closing_region(ga, hq, gq, letters, off, maxK=8):\n    j = 2 - ga\n    if j < 0 or gq < j or off < j or T - hq <= j:\n        return None\n",
    "def closing_region(ga, hq, gq, letters, off, maxK=8, ha=None):\n    j = 2 - ga\n    if j < 0 or gq < j or off < j or T - hq <= j:\n        return None\n    wide = ha is not None and T - ha > 3\n    if wide and (T - ha != 4 or off <= j):\n        return None\n")
rep("    toks = []\n    num = 0      # number of left-movers after rho* seen so far\n", "    toks = [(\"R\", T - 1)] if wide else []      # wide: R_(q-1) with one cell left\n    num = 0      # number of left-movers after rho* seen so far\n")
rep('    return {"K": K, "toks": toks, "hl": hl, "j": j, "need_tag": (T % 3 - gq - sum(g for h, g in letters[:K])) % 3}',
    '    return {"K": K, "toks": toks, "hl": hl, "j": j, "wide": wide, "need_tag": (T % 3 - gq - sum(g for h, g in letters[:K]) - (ga if wide else 0)) % 3}')
open(W + "seam_lib4.py", "w", encoding="utf-8").write(s)
# the checker
c = open(W + "seam_check3.py", encoding="utf-8").read()
def repc(old, new, cnt=1):
    global c
    assert c.count(old) == cnt, (c.count(old), old[:100])
    c = c.replace(old, new)
repc("import seam_lib3 as seam_lib2\n", "import seam_lib4 as seam_lib2\n")
repc('usage: seam_check3.py a b count seed [alphabet mask=63] [extra left-movers in the closing part=0]"""', 'seam_check4: with the wide variant of seam_lib4 (width 5, need 1 before the block).\nusage: seam_check4.py a b count seed [alphabet mask=63] [extra left-movers in the closing part=0]"""')
repc("            reg = seam_lib2.closing_region(ga, hq, gq, [let[(q + m) % a] for m in range(1, a - 1)], off)\n", "            reg = seam_lib2.closing_region(ga, hq, gq, [let[(q + m) % a] for m in range(1, a - 1)], off, ha=let[(q - 1) % a][0])\n")
repc("            base = (s + 4) % n\n", "            wide = reg[\"wide\"]\n            if wide:      # R_(q-1) jumps over the block once more\n                y = list(y)\n                t0, t1, t2, t3 = y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n]\n                y[s % n], y[(s + 1) % n], y[(s + 2) % n], y[(s + 3) % n] = t1, t2, t3, t0\n            base = (s + 3) % n if wide else (s + 4) % n\n")
repc("            rows = [(let[(q + m) % a][0], let[(q + m) % a][1], None) for m in range(K + 1, a)]      # R_(q+K+1) .. R_(q-1)\n", "            rows = [(let[(q + m) % a][0], let[(q + m) % a][1], None) for m in range(K + 1, a - 1 if wide else a)]      # R_(q+K+1) .. R_(q-1), or .. R_(q-2)\n            why[(\"wide\" if wide else \"plain\", \"lines\")] = why.get((\"wide\" if wide else \"plain\", \"lines\"), 0) + 1\n")
repc("            if model[:m] == rk[:m]:\n                same += 1\n", "            if model[:m] == rk[:m]:\n                same += 1\n                why[(\"wide\" if wide else \"plain\", \"equal\")] = why.get((\"wide\" if wide else \"plain\", \"equal\"), 0) + 1\n")
repc("tested = 0\n", "tested = 0\nwhy = {}\n", 1)
c += "\nprint(sorted(why.items()))\n"
open(W + "seam_check4.py", "w", encoding="utf-8").write(c)
print("written seam_lib4.py, seam_check4.py")
