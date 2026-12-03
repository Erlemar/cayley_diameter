W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
t = open(W + "_patch_dirt.py", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global t
    assert t.count(old) == cnt, (t.count(old), old[:90])
    t = t.replace(old, new)
rep("""    auto it = GCACHE2.find(key); if (it != GCACHE2.end()) return it->second;
    std::vector<Edge2> &out = GCACHE2[key];
    int r = z.r;
    for (int k = 0; k + 1 < r; k++) { if (z.G[k] + p[k] > z.G[k + 1] + p[k + 1]) return out; if (z.G[k] + z.c[k] > z.G[k + 1] + z.c[k + 1]) return out; }
    for (int k = 0; k < r; k++) if (p[k] > z.c[k] || z.G[k] + z.c[k] > z.NL) return out;
    int a0[48], tyr[48], rowofrank[48]; int m = build(z, p, a0, tyr, rowofrank); if (m > 24) return out;
""",
"""    { const std::vector<Edge2> *hit = 0;
#pragma omp critical(g2cache)
      { auto it = GCACHE2.find(key); if (it != GCACHE2.end()) hit = &it->second; }
      if (hit) return *hit; }
    std::vector<Edge2> out; long long mynodes = 0;
    auto finish = [&]() -> const std::vector<Edge2> & { const std::vector<Edge2> *res = 0;
#pragma omp critical(g2cache)
      { auto it2 = GCACHE2.find(key); if (it2 == GCACHE2.end()) { std::vector<Edge2> &v = GCACHE2[key]; v.swap(out); res = &v; gcalls += 1; gnodes += mynodes; } else res = &it2->second; }
      return *res; };
    int r = z.r;
    for (int k = 0; k + 1 < r; k++) { if (z.G[k] + p[k] > z.G[k + 1] + p[k + 1] || z.G[k] + z.c[k] > z.G[k + 1] + z.c[k + 1]) return finish(); }
    for (int k = 0; k < r; k++) { if (p[k] > z.c[k] || z.G[k] + z.c[k] > z.NL) return finish(); }
    int a0[48], tyr[48], rowofrank[48]; int m = build(z, p, a0, tyr, rowofrank); if (m > 24) { return finish(); }
""")
rep("if (!((e >> 7) ? dapply(a0, posL, nL, e) : dapply(a0, posR, nR, e))) return out; } }\n    gcalls++;\n", "if (!((e >> 7) ? dapply(a0, posL, nL, e) : dapply(a0, posR, nR, e))) return finish(); } }\n")
rep("                A2 kk = packarr(b, m); if (seen.count(kk)) continue; seen[kk] = d; gnodes++;\n                std::string pp; u64 d2;", "                A2 kk = packarr(b, m); if (seen.count(kk)) { continue; } seen[kk] = d; mynodes += 1;\n                std::string pp; u64 d2;")
rep("    for (auto &e : found) out.push_back(Edge2{ e.first.first, e.first.second, e.second });\n    return out;\n}", "    for (auto &e : found) out.push_back(Edge2{ e.first.first, e.first.second, e.second });\n    return finish();\n}")
open(W + "_patch_dirt.py", "w", encoding="utf-8").write(t)
print("patch file fixed")
