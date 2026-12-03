W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "seam_lib2.py", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:100])
    s = s.replace(old, new)
rep('"""Lines of the retyped lap route for tight rings with any letters (h; g), b = 1 mod 3: the closing part in general.',
    '"""seam_lib3: seam_lib2 for both widths.  T = 4 for b = 1 mod 3 and T = 5 for b = 2 mod 3 (set seam_lib3.T before use).\nLines of the retyped lap route for tight rings with any letters (h; g): the closing part in general.')
rep("def closing_region(ga, hq, gq, letters, off, maxK=8):\n    j = 2 - ga\n    if j < 0 or gq < j or off < j or 4 - hq <= j:\n        return None\n    needL = max(5, off + 3)",
    "T = 4\nNEEDL_EXTRA = 0      # further left-movers that the closing part must contain (for experiments)\n\n\ndef closing_region(ga, hq, gq, letters, off, maxK=8):\n    j = 2 - ga\n    if j < 0 or gq < j or off < j or T - hq <= j:\n        return None\n    needL = max(T + 1, off + 3) + NEEDL_EXTRA")
rep('"need_tag": (1 - gq - sum(g for h, g in letters[:K])) % 3}', '"need_tag": (T % 3 - gq - sum(g for h, g in letters[:K])) % 3}')
rep("        toks += [(\"L\", None)] * max(0, 4 - h - g)", "        toks += [(\"L\", None)] * max(0, T - h - g)")
rep("            t = i + 4 - h\n", "            t = i + T - h\n")
rep("            t = i + 4 + hl\n", "            t = i + T + hl\n")
rep("    k4 = 4 - j - 1      # index, among the left-typed tokens of the line, of the 4th left-typed place after rho*", "    k4 = T - j - 1      # index, among the left-typed tokens of the line, of the T-th left-typed place after rho*")
open(W + "seam_lib3.py", "w", encoding="utf-8").write(s)
c = open(W + "seam_check2.py", encoding="utf-8").read()
def repc(old, new, cnt=1):
    global c
    assert c.count(old) == cnt, (c.count(old), old[:100])
    c = c.replace(old, new)
repc('"""Check of seam_lib2 against the true remainder: random tight rings over an alphabet, b = 1 mod 3.\nusage: seam_check2.py a b count seed [alphabet mask=63]"""',
     '"""Check of seam_lib3 against the true remainder: random tight rings over an alphabet, b = 1 or 2 mod 3.\nusage: seam_check3.py a b count seed [alphabet mask=63] [extra left-movers in the closing part=0]"""')
repc("import seam_lib2\n", "import seam_lib3 as seam_lib2\n")
repc("assert b % 3 == 1\n", "assert b % 3 in (1, 2)\nTT = 4 if b % 3 == 1 else 5\nseam_lib2.T = TT\nseam_lib2.NEEDL_EXTRA = int(sys.argv[6]) if len(sys.argv) > 6 else 0\n")
repc("    p = (b - 4) // 3\n", "    p = (b - TT) // 3\n")
repc("        for off in range(0, 4):\n", "        for off in range(0, TT):\n")
open(W + "seam_check3.py", "w", encoding="utf-8").write(c)
print("written seam_lib3.py, seam_check3.py")
