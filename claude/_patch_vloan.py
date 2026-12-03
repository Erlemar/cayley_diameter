import re
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)
# marker for "no value", and the loan of a front
rep("static const int VA = 5, NV = 36 * VA * VA, NV1 = 6 * VA * VA;",
    "static const int NOV = -128;      // no value\nstatic int VB = 0;                 // a front may be in debt by at most VB (its moves are paid in advance, PROF_VLOAN)\nstatic const int VA = 5, NV = 36 * VA * VA, NV1 = 6 * VA * VA;")
# launches
rep("{ int v1 = nd.V1[widx(l, a, b)]; if (v1 < 0) continue;", "{ int v1 = nd.V1[widx(l, a, b)]; if (v1 == NOV) continue; if (v1 + CR < 0) continue;")
# V1 from V
rep("for (int i = 0; i < NV1; i++) out.V1[i] = -1;", "for (int i = 0; i < NV1; i++) out.V1[i] = NOV;")
rep("{ int v = nd.V[vidx(x, l, a, b)]; if (v >= 0) out.V1[widx(x, a, b)] = (signed char)std::min(v + CR, CMAX); }", "{ int v = nd.V[vidx(x, l, a, b)]; if (v != NOV) out.V1[widx(x, a, b)] = (signed char)std::min(v + CR, CMAX); }")
rep("for (int i = 0; i < NV; i++) out.V[i] = -1;", "for (int i = 0; i < NV; i++) out.V[i] = NOV;")
# rolling
rep("if (nd.V[vidx(y, l, a, b)] >= 0) { any = true; break; }", "if (nd.V[vidx(y, l, a, b)] != NOV) { any = true; break; }")
rep("const std::vector<std::pair<std::string, int> > &ps = paths_from(z, p0); int best = -1;", "const std::vector<std::pair<std::string, int> > &ps = paths_from(z, p0); int best = -1000;")
rep("int v = nd.V[vidx(y, l, a, b)]; if (v < 0) continue; int nv = v - MC * pr.second; if (nv > best) best = nv; }", "int v = nd.V[vidx(y, l, a, b)]; if (v == NOV) continue; int nv = v - MC * pr.second; if (nv > best) best = nv; }")
rep("if (best >= 0) { int id = vidx(x, y, a1, b1); int v = std::min(best + CR, CMAX); if (v > out.V[id]) out.V[id] = (signed char)v; } } }",
    "if (best + CR >= -VB) { int id = vidx(x, y, a1, b1); int v = std::min(best + CR, CMAX); if (v > out.V[id]) out.V[id] = (signed char)v; } } }")
# deferring
rep("int nv = e.second - MC * pr.second; if (nv < 0) continue; int id = vidx(x, y, a1, b1); if (nv > out.V[id]) out.V[id] = (signed char)std::min(nv, CMAX); } } }",
    "int nv = e.second - MC * pr.second; if (nv < -VB) continue; int id = vidx(x, y, a1, b1); if (nv > out.V[id]) out.V[id] = (signed char)std::min(nv, CMAX); } } }")
# initial values everywhere
s = s.replace("cur.V[i] = -1;", "cur.V[i] = NOV;").replace("cur.V1[i] = -1;", "cur.V1[i] = NOV;").replace("n0.V[i] = -1;", "n0.V[i] = NOV;").replace("n0.V1[i] = -1;", "n0.V1[i] = NOV;")
assert "V[i] = -1" not in s and "V1[i] = -1" not in s
# modes that compute a best credit: start from "none"
s = s.replace("int b1 = -1, b2 = -1; for (auto &e : nx.f) if (e.second > b1) b1 = e.second; for (int i = 0; i < NV; i++) if (nx.V[i] > b2) b2 = nx.V[i]; for (int i = 0; i < NV1; i++) if (nx.V1[i] > b2) b2 = nx.V1[i];\n                printf(\" %d/%d\", b1, b2); if (b1 < 0 && b2 < 0)",
              "int b1 = -1, b2 = NOV; for (auto &e : nx.f) if (e.second > b1) b1 = e.second; for (int i = 0; i < NV; i++) if (nx.V[i] > b2) b2 = nx.V[i]; for (int i = 0; i < NV1; i++) if (nx.V1[i] > b2) b2 = nx.V1[i];\n                printf(\" %d/%d\", b1, b2 == NOV ? -99 : b2); if (b1 < 0 && b2 == NOV)")
rep("step(cur, w[t % P], nx); b1 = -1; for (auto &e : nx.f) if (e.second > b1) b1 = e.second; for (int i = 0; i < NV; i++) if (nx.V[i] > b1) b1 = nx.V[i]; for (int i = 0; i < NV1; i++) if (nx.V1[i] > b1) b1 = nx.V1[i];\n                if (b1 < 0) { dead[wi] = t + 1; break; }",
    "step(cur, w[t % P], nx); b1 = NOV; for (auto &e : nx.f) if (e.second > b1) b1 = e.second; for (int i = 0; i < NV; i++) if (nx.V[i] > b1) b1 = nx.V[i]; for (int i = 0; i < NV1; i++) if (nx.V1[i] > b1) b1 = nx.V1[i];\n                if (b1 == NOV) { dead[wi] = t + 1; break; }")
# the old single-thread loop of profauto7 (kept for reference): best and the empty test
rep("int best = -1; for (auto &e : nn.f) if (e.second > best) best = e.second; for (int i = 0; i < NV; i++) if (nn.V[i] > best) best = nn.V[i]; for (int i = 0; i < NV1; i++) if (nn.V1[i] > best) best = nn.V1[i];",
    "int best = NOV; for (auto &e : nn.f) if (e.second > best) best = e.second; for (int i = 0; i < NV; i++) if (nn.V[i] > best) best = nn.V[i]; for (int i = 0; i < NV1; i++) if (nn.V1[i] > best) best = nn.V1[i];")
s = s.replace("if (best < 0) { emptyAt", "if (best == NOV) { emptyAt")
# dump
s = s.replace("if (o.V[vidx(x, y, a, b)] >= 0) fprintf(fo,", "if (o.V[vidx(x, y, a, b)] != NOV) fprintf(fo,").replace("if (o.V1[widx(x, a, b)] >= 0) fprintf(fo,", "if (o.V1[widx(x, a, b)] != NOV) fprintf(fo,")
rep("    if (getenv(\"PROF_TAGS\")) TAGS = atoi(getenv(\"PROF_TAGS\"));", "    if (getenv(\"PROF_TAGS\")) TAGS = atoi(getenv(\"PROF_TAGS\"));\n    if (getenv(\"PROF_VLOAN\")) VB = atoi(getenv(\"PROF_VLOAN\"));")
open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
for fn in ("profauto8_loop.txt", "profauto9_loop.txt"):
    t = open(W + fn, encoding="utf-8").read()
    t = t.replace("int best = -1; for (auto &e : nn.f) if (e.second > best) best = e.second;", "int best = NOV; for (auto &e : nn.f) if (e.second > best) best = e.second;")
    t = t.replace("if (best < 0) { if (empl[bi] < 0) empl[bi] = l; continue; }", "if (best == NOV) { if (empl[bi] < 0) empl[bi] = l; continue; }")
    t = t.replace("if (best < 0) { if (empl[hh - head] < 0) empl[hh - head] = l; continue; }", "if (best == NOV) { if (empl[hh - head] < 0) empl[hh - head] = l; continue; }")
    open(W + fn, "w", encoding="utf-8").write(t)
print("patched: fronts may be in debt")
