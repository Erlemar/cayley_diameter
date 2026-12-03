"""Builds seamtest7.cpp from seamtest6.cpp: the WIDE seams of width 5 (see seam_lib4.py).  When the right-mover before
the block has need 1 it jumps over the block once more and joins the closing part as a first row with one cell.
Output lines get an eighth field before the colon: 1 for a wide seam, 0 otherwise."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
import os
SEAM_MEMO = os.environ.get("SEAM_MEMO", "0") == "1"      # build seamtest8 (with the memo of lines) instead
s = open(W + "seamtest6.cpp", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)


rep("// seamtest6: seamtest5.cpp for the line of width TT", "// seamtest7: seamtest6.cpp with the wide seams of width 5 (see mk_seamtest7.py).\n// seamtest6: seamtest5.cpp for the line of width TT")
rep("struct Seam { int ga, hq, gq, off, K, tag, j, hl;", "struct Seam { int ga, hq, gq, off, K, tag, j, hl, wide = 0, cred = 0;")
rep("    int j = 2 - s.ga; if (j < 0 || s.gq < j || s.off < j || TT - s.hq <= j) return false;", "    int j = 2 - s.ga; if (j < 0 || s.gq < j || s.off < j || TT - s.hq <= j) return false;\n    if (s.wide && s.off <= j) return false;")
rep("    K += GUARD; s.K = K; s.j = j; s.kind.clear(); s.hh.clear(); s.rpos.clear(); int num = 0; bool lam = false;",
    "    K += GUARD; s.K = K; s.j = j; s.kind.clear(); s.hh.clear(); s.rpos.clear(); int num = 0; bool lam = false;\n    if (s.wide) { s.kind.push_back(0); s.hh.push_back(TT - 1); }      // R_(q-1) with one cell left, no own left-mover")
rep("s.tag = ((TT % 3 - sg) % 3 + 3) % 3;", "s.tag = ((TT % 3 - sg - (s.wide ? s.ga : 0)) % 3 + 30) % 3; s.cred = TT * (K + 1) + (s.wide ? TT - 3 : 0);")
s = s.replace("TT * (s.K + 1)", "s.cred")
assert s.count("s.cred") >= 5
rep("            for (int off = 0; off <= TT - 1; off++) { Seam s; s.ga = ga; s.hq = hq; s.gq = gq; s.off = off; s.let = let; if (!let.empty() && closing_region(s)) out.push_back(s); }",
    "            for (int wd = 0; wd <= 1; wd++) { if (wd == 0 && !okplain) continue; if (wd == 1 && !okwide) continue;\n                for (int off = 0; off <= TT - 1; off++) { Seam s; s.ga = ga; s.hq = hq; s.gq = gq; s.off = off; s.let = let; s.wide = wd; if (!let.empty() && closing_region(s)) out.push_back(s); } }")
# the recursion needs the two flags: make them static variables set before the call
rep("        bool okA = false; for (int ha = 1; ha <= 2; ha++) if (inal((ha - 1) * 3 + ga) && ga <= hq && hq <= ga + ha && TT - ha <= 3) okA = true;\n        if (!okA) continue;",
    "        okplain = false; okwide = false; for (int ha = 1; ha <= 2; ha++) if (inal((ha - 1) * 3 + ga) && ga <= hq && hq <= ga + ha) { if (TT - ha <= 3) okplain = true; else if (TT - ha == 4) okwide = true; }\n        if (!okplain && !okwide) continue;")
rep("static const int GUARD = 2; static int TT = 4;", "static const int GUARD = 2; static int TT = 4; static bool okplain = true, okwide = false;")
rep("snprintf(head, sizeof head, \"%d %d %d %s %d %d %d : %d %d %d %d %s\", s.ga, s.hq, s.gq, ls.c_str(), s.off, s.K, s.tag, tested, passed, failed, und,",
    "snprintf(head, sizeof head, \"%d %d %d %s %d %d %d %d : %d %d %d %d %s\", s.ga, s.hq, s.gq, ls.c_str(), s.off, s.K, s.tag, s.wide, tested, passed, failed, und,")
# states with open pairs (a code after a tilde) are not used by the closing tests
rep("std::string ps(tok, c - tok); if (ps == \"=\") ps = \"\"; f.prof.push_back(std::make_pair(ps, atoi(c + 1))); }",
    "std::string ps(tok, c - tok); if (ps.find((char)126) != std::string::npos) continue; if (ps == \"=\") ps = \"\"; f.prof.push_back(std::make_pair(ps, atoi(c + 1))); }")
exec(open(W + "_patch_seamfilter.py", encoding="utf-8").read())
if SEAM_MEMO:
    exec(open(W + "_patch_seammemo.py", encoding="utf-8").read())
    exec(open(W + "_patch_anytag.py", encoding="utf-8").read())
    exec(open(W + "_patch_bonus.py", encoding="utf-8").read())
    exec(open(W + "_patch_seamrho.py", encoding="utf-8").read())
    exec(open(W + "_patch_seamgw.py", encoding="utf-8").read())
    exec(open(W + "_patch_seamd0.py", encoding="utf-8").read())
    exec(open(W + "_patch_seamfail.py", encoding="utf-8").read())
    exec(open(W + "_patch_seamfilter2.py", encoding="utf-8").read())
open(W + ("seamtest8.cpp" if SEAM_MEMO else "seamtest7.cpp"), "w", encoding="utf-8").write(s)
print("written seamtest7.cpp")
# cover check and verification with the wide seams
c = open(W + "cover_check3.py", encoding="utf-8").read()
def repc(old, new, cnt=1):
    global c
    assert c.count(old) == cnt, (c.count(old), old[:100])
    c = c.replace(old, new)
repc("import seam_lib3 as seam_lib2\n", "import seam_lib4 as seam_lib2\n")
repc("    ga, hq, gq, let, off, K, tag = left.split()\n", "    flds = left.split()\n    ga, hq, gq, let, off, K, tag = flds[:7]\n    wide = int(flds[7]) if len(flds) > 7 else 0\n")
repc("    key = (int(ga), int(hq), int(gq), let, int(off))\n", "    key = (int(ga), int(hq), int(gq), let, int(off), wide)\n")
repc("    if TT - (win[0] // 3 + 1) > 3:\n        return False      # the row of the right-mover before the block must fit into the block\n", "    ha = win[0] // 3 + 1\n")
repc("        reg = seam_lib2.closing_region(ga, hq, gq, rest, off, maxK=MAXK)\n", "        reg = seam_lib2.closing_region(ga, hq, gq, rest, off, maxK=MAXK, ha=ha)\n")
repc("        key = (ga, hq, gq, \"\".join(str(l) for l in win[2:2 + K + GUARD]), off)\n", "        key = (ga, hq, gq, \"\".join(str(l) for l in win[2:2 + K + GUARD]), off, 1 if reg[\"wide\"] else 0)\n")
open(W + "cover_check4.py", "w", encoding="utf-8").write(c)
print("written cover_check4.py")

exec(open(W + "_patch_cover4.py", encoding="utf-8").read())
