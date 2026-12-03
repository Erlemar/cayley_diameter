"""Builds seamtest6.cpp from seamtest5.cpp: the same closing tests for the line of width TT (environment SEG_T,
4 for b = 1 mod 3 and 5 for b = 2 mod 3).  For width 5 the right-mover before the block must have need 2 (its row
is the block); this is a condition on the letter before rho*, which the covering check applies."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "seamtest5.cpp", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)


rep("// seamtest5: seamtest4.cpp with two more rows", "// seamtest6: seamtest5.cpp for the line of width TT = 4 or 5 (environment SEG_T), see mk_seamtest6.py.\n// seamtest5: seamtest4.cpp with two more rows")
rep("static const int GUARD = 2;", "static const int GUARD = 2; static int TT = 4;")
rep("if (j < 0 || s.gq < j || s.off < j || 4 - s.hq <= j) return false;", "if (j < 0 || s.gq < j || s.off < j || TT - s.hq <= j) return false;")
rep("int needL = std::max(5, s.off + 3);", "int needL = std::max(TT + 1, s.off + 3);")
rep("s.tag = ((1 - sg) % 3 + 3) % 3;", "s.tag = ((TT % 3 - sg) % 3 + 3) % 3;")
rep("disp[N] = s.kind[i] == 0 ? 4 - s.hh[i] : (s.kind[i] == 1 ? 4 + s.hl : 0);", "disp[N] = s.kind[i] == 0 ? TT - s.hh[i] : (s.kind[i] == 1 ? TT + s.hl : 0);")
rep("int k4 = 4 - s.j - 1;", "int k4 = TT - s.j - 1;")
rep("if (N > 40) return -1;", "if (N > 48) return -1;")
rep("for (int off = 0; off <= 3; off++)", "for (int off = 0; off <= TT - 1; off++)")
rep("rowc[k] = t == '-' ? 4 - rowh[k] : t - 48;", "rowc[k] = t == '-' ? TT - rowh[k] : t - 48;")
rep("int tmax = (pv.second + 4 * (s.K + 1)) / 3;", "int tmax = (pv.second + TT * (s.K + 1)) / 3;")
rep("if (M >= 0) { res = pv.second + 4 * (s.K + 1) - 3 * M; break; } }", "if (M >= 0) { res = pv.second + TT * (s.K + 1) - 3 * M; break; } }")
s = s.replace("a > 4 - (lx / 3 + 1) || b > 4 - (ly / 3 + 1)", "a > TT - (lx / 3 + 1) || b > TT - (ly / 3 + 1)")
rep("int cred = v[4] + 4 * (s.K + 1); int M = S.solve(rk, N, cred / 3, NODES);", "int cred = v[4] + TT * (s.K + 1); if (cred < 0) continue; int M = S.solve(rk, N, cred / 3, NODES);")
rep("int cred = v[3] + 4 * (s.K + 1); int M = S.solve(rk, N, cred / 3, NODES);", "int cred = v[3] + TT * (s.K + 1); if (cred < 0) continue; int M = S.solve(rk, N, cred / 3, NODES);")
rep("        bool okA = false; for (int ha = 1; ha <= 2; ha++) if (inal((ha - 1) * 3 + ga) && ga <= hq && hq <= ga + ha) okA = true;",
    "        bool okA = false; for (int ha = 1; ha <= 2; ha++) if (inal((ha - 1) * 3 + ga) && ga <= hq && hq <= ga + ha && TT - ha <= 3) okA = true;")
rep("int main(int argc, char **argv) {\n", "int main(int argc, char **argv) {\n    if (getenv(\"SEG_T\")) TT = atoi(getenv(\"SEG_T\"));\n")
assert "4 * (s.K" not in s
open(W + "seamtest6.cpp", "w", encoding="utf-8").write(s)
print("written seamtest6.cpp")
