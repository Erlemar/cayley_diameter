"""Builds seamtest5.cpp from seamtest4.cpp, and adds the deferred values to the dump of profauto7.cpp.

seamtest5: closing tests that can also launch a front.
  * every seam has two more rows R_(q+K+1), R_(q+K+2) in its closing part (ordinary rows: nothing special reaches them);
  * a function passes when one of the following lines is sorted within the credit:
      (a) closing part, zone rows of an ordinary state (as seamtest4);
      (b) for a deferred value V(x, y, a, b) with x, y = letters of the last two closing rows: the closing part in which
          these two rows only make a and b steps (the front is launched from the closing part itself);
      (c) for a pending value W(x, a, b) (the letter y is the newest letter of the function) with x = letter of the last
          closing row: the closing part in which this row makes a steps, followed by the row y making b steps.
    In (b) and (c) the credit is the deferred value plus 4 for every right-typed token of the closing part.
"""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"

# ---- the dump of profauto7.cpp
s = open(W + "profauto7.cpp", encoding="utf-8").read()
old = "            fprintf(fo, \"%c\", 10); }\n        fclose(fo); }"
new = ("            for (int x = 0; x < 6; x++) for (int y = 0; y < 6; y++) for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) if (o.V[vidx(x, y, a, b)] >= 0) fprintf(fo, \" V%d%d%d%d:%d\", x, y, a, b, (int)o.V[vidx(x, y, a, b)]);\n"
       "            for (int x = 0; x < 6; x++) for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) if (o.V1[(x * 4 + a) * 4 + b] >= 0) fprintf(fo, \" W%d%d%d:%d\", x, a, b, (int)o.V1[(x * 4 + a) * 4 + b]);\n"
       "            fprintf(fo, \"%c\", 10); }\n        fclose(fo); }")
if "fprintf(fo, \" V%d%d%d%d:%d\"" not in s:
    assert s.count(old) == 1
    s = s.replace(old, new)
    open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
    print("profauto7.cpp: the dump now lists the deferred values")

# ---- seamtest5
s = open(W + "seamtest4.cpp", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)


rep("// seamtest4: as seamtest3c.cpp for the functions", "// seamtest5: seamtest4.cpp with two more rows in every closing part and with tests that launch a front from a\n// deferred value (see mk_seamtest5.py).\n// seamtest4: as seamtest3c.cpp for the functions")
rep("struct Seam { int ga, hq, gq, off, K, tag, j, hl; std::vector<int> let; std::vector<int> kind, hh; };",
    "struct Seam { int ga, hq, gq, off, K, tag, j, hl; std::vector<int> let; std::vector<int> kind, hh; std::vector<int> rpos; };\nstatic const int GUARD = 2;")
rep("    if (K != (int)s.let.size()) return false;\n    s.K = K; s.j = j; s.kind.clear(); s.hh.clear(); int num = 0; bool lam = false;",
    "    if (K < 0 || K + GUARD != (int)s.let.size()) return false;\n    K += GUARD; s.K = K; s.j = j; s.kind.clear(); s.hh.clear(); s.rpos.clear(); int num = 0; bool lam = false;")
rep("        s.kind.push_back(0); s.hh.push_back(h);\n", "        s.rpos.push_back((int)s.kind.size()); s.kind.push_back(0); s.hh.push_back(h);\n")
# the builder takes overrides for the steps of closing rows
rep("static int build_line(const Seam &s, const int *rowc, const int *rowg, const int *rowp, int nrows, int *rk) {\n    int kind[64], disp[64]; int N = 0;\n    for (size_t i = 0; i < s.kind.size(); i++) { kind[N] = s.kind[i]; disp[N] = s.kind[i] == 0 ? 4 - s.hh[i] : (s.kind[i] == 1 ? 4 + s.hl : 0); N++; }",
    "static int build_line(const Seam &s, const int *rowc, const int *rowg, const int *rowp, int nrows, int *rk, int ovrow1 = -1, int ov1 = 0, int ovrow2 = -1, int ov2 = 0) {\n    int kind[64], disp[64]; int N = 0;\n    for (size_t i = 0; i < s.kind.size(); i++) { kind[N] = s.kind[i]; disp[N] = s.kind[i] == 0 ? 4 - s.hh[i] : (s.kind[i] == 1 ? 4 + s.hl : 0); N++; }\n    if (ovrow1 >= 0) disp[s.rpos[ovrow1]] = ov1;\n    if (ovrow2 >= 0) disp[s.rpos[ovrow2]] = ov2;")
rep("struct Fn { int tag; std::string ctx; std::vector<std::pair<std::string, int> > prof; };",
    "struct Fn { int tag; std::string ctx; std::vector<std::pair<std::string, int> > prof; std::vector<std::vector<int> > vv, ww; };")
rep("            while ((tok = strtok(0, \" \\n\\r\"))) { char *c = strchr(tok, ':');",
    "            while ((tok = strtok(0, \" \\n\\r\"))) { char *c = strchr(tok, ':');\n                if (tok[0] == 'V') { f.vv.push_back({ tok[1] - 48, tok[2] - 48, tok[3] - 48, tok[4] - 48, atoi(c + 1) }); continue; }\n                if (tok[0] == 'W') { f.ww.push_back({ tok[1] - 48, tok[2] - 48, tok[3] - 48, atoi(c + 1) }); continue; }")
# tests (b) and (c) after the ordinary states
old = "            if (res >= 0) passed++; else { if (undecided) und++; else failed++; if (firstfail.empty()) firstfail = f.ctx; if (STOP) break; }"
new = ("            if (res < 0) {      // (b): launch from the closing part\n"
       "                int K = s.K; int lx = s.let[K - 2], ly = s.let[K - 1];\n"
       "                for (const auto &v : f.vv) { if (v[0] != lx || v[1] != ly) continue; int a = v[2], b = v[3]; if (b > ly % 3 || a > lx % 3 + b || a > 4 - (lx / 3 + 1) || b > 4 - (ly / 3 + 1)) continue;\n"
       "                    int rk[64]; int N = build_line(s, rowh, rowg, rowp, 0, rk, K - 2, a, K - 1, b); if (N < 0) continue;\n"
       "                    int cred = v[4] + 4 * (s.K + 1); int M = S.solve(rk, N, cred / 3, NODES); if (M == -2) { undecided = true; continue; } if (M >= 0) { res = cred - 3 * M; break; } } }\n"
       "            if (res < 0) {      // (c): the newest row of the function is the row y of a pending value\n"
       "                int K = s.K; int lx = s.let[K - 1]; int ly = f.ctx[0] - 48;\n"
       "                for (const auto &v : f.ww) { if (v[0] != lx) continue; int a = v[1], b = v[2]; if (b > ly % 3 || a > lx % 3 + b || a > 4 - (lx / 3 + 1) || b > 4 - (ly / 3 + 1)) continue;\n"
       "                    int rc[2] = { b, 0 }, rg[2] = { ly % 3, 0 }, rp[2] = { 0, 0 }; int rk[64]; int N = build_line(s, rc, rg, rp, 1, rk, K - 1, a); if (N < 0) continue;\n"
       "                    int cred = v[3] + 4 * (s.K + 1); int M = S.solve(rk, N, cred / 3, NODES); if (M == -2) { undecided = true; continue; } if (M >= 0) { res = cred - 3 * M; break; } } }\n"
       "            if (res >= 0) passed++; else { if (undecided) und++; else failed++; if (firstfail.empty()) firstfail = f.ctx; if (STOP) break; }")
rep(old, new)
# seam enumeration: the closing part may have MAXK + GUARD rows
rep("            if ((int)let.size() >= MAXK) return;", "            if ((int)let.size() >= MAXK + GUARD) return;")
open(W + "seamtest5.cpp", "w", encoding="utf-8").write(s)
print("written seamtest5.cpp")
