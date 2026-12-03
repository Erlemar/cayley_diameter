"""Builds profauto8.cpp from profauto7.cpp: parallel batches (OpenMP), caches protected by locks."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)


rep("// profauto7: clean states of the thin line with exact gadgets (profauto6.cpp), with DEFERRED regions.",
    "// profauto8: profauto7.cpp with parallel batches (OpenMP); the caches are protected by locks.  PROF_BATCH = functions\n// in one batch (default 256).\n// profauto7: clean states of the thin line with exact gadgets (profauto6.cpp), with DEFERRED regions.")
rep("#include <algorithm>\ntypedef unsigned long long u64;", "#include <algorithm>\n#include <omp.h>\ntypedef unsigned long long u64;")
rep("static std::unordered_map<std::string, std::vector<Edge> > GCACHE; static long long gnodes = 0, gcalls = 0;",
    "static std::unordered_map<std::string, std::vector<Edge> > GCACHE; static long long gnodes = 0, gcalls = 0; static omp_lock_t GLOCK, PLOCK;")
old_g = "    auto it = GCACHE.find(key); if (it != GCACHE.end()) return it->second;\n    gcalls++; std::vector<Edge> &out = GCACHE[key];\n    int r = z.r;"
new_g = ("    { const std::vector<Edge> *hit = 0; omp_set_lock(&GLOCK); auto it = GCACHE.find(key); if (it != GCACHE.end()) hit = &it->second; omp_unset_lock(&GLOCK); if (hit) return *hit; }\n"
         "    std::vector<Edge> out; long long mynodes = 0;\n"
         "    auto finish = [&]() -> const std::vector<Edge> & { omp_set_lock(&GLOCK); auto it2 = GCACHE.find(key); const std::vector<Edge> *res; if (it2 == GCACHE.end()) { std::vector<Edge> &v = GCACHE[key]; v.swap(out); res = &v; gcalls++; gnodes += mynodes; } else res = &it2->second; omp_unset_lock(&GLOCK); return *res; };\n"
         "    int r = z.r;")
rep(old_g, new_g)
rep("    for (int k = 0; k + 1 < r; k++) { if (z.G[k] + p[k] > z.G[k + 1] + p[k + 1]) return out; if (z.G[k] + z.c[k] > z.G[k + 1] + z.c[k + 1]) return out; }\n    for (int k = 0; k < r; k++) if (p[k] > z.c[k] || z.G[k] + z.c[k] > z.NL) return out;\n    int a0[48], tyr[48], rowofrank[48]; int m = build(z, p, a0, tyr, rowofrank); if (m > 24) return out;",
    "    for (int k = 0; k + 1 < r; k++) { if (z.G[k] + p[k] > z.G[k + 1] + p[k + 1]) return finish(); if (z.G[k] + z.c[k] > z.G[k + 1] + z.c[k + 1]) return finish(); }\n    for (int k = 0; k < r; k++) if (p[k] > z.c[k] || z.G[k] + z.c[k] > z.NL) return finish();\n    int a0[48], tyr[48], rowofrank[48]; int m = build(z, p, a0, tyr, rowofrank); if (m > 24) return finish();")
rep("                A2 kk = packarr(b, m); if (seen.count(kk)) continue; seen[kk] = d; gnodes++;", "                A2 kk = packarr(b, m); if (seen.count(kk)) continue; seen[kk] = d; mynodes++;")
rep("    for (auto &e : found) out.push_back(Edge{ e.first, e.second });\n    return out;\n}\n// states of the standard part",
    "    for (auto &e : found) out.push_back(Edge{ e.first, e.second });\n    return finish();\n}\n// states of the standard part")
old_p = "    auto it = PCACHE.find(key); if (it != PCACHE.end()) return it->second;\n    std::vector<std::pair<std::string, int> > &out = PCACHE[key];"
new_p = ("    { const std::vector<std::pair<std::string, int> > *hit = 0; omp_set_lock(&PLOCK); auto it = PCACHE.find(key); if (it != PCACHE.end()) hit = &it->second; omp_unset_lock(&PLOCK); if (hit) return *hit; }\n"
         "    std::vector<std::pair<std::string, int> > out;")
rep(old_p, new_p)
rep("    for (auto &e : dist) out.push_back(e);\n    return out;\n}",
    "    for (auto &e : dist) out.push_back(e);\n    { omp_set_lock(&PLOCK); auto it2 = PCACHE.find(key); const std::vector<std::pair<std::string, int> > *res; if (it2 == PCACHE.end()) { std::vector<std::pair<std::string, int> > &v = PCACHE[key]; v.swap(out); res = &v; } else res = &it2->second; omp_unset_lock(&PLOCK); return *res; }\n}")
rep("int main(int argc, char **argv) {\n    if (getenv(\"SEG_T\")) TT = atoi(getenv(\"SEG_T\"));", "int main(int argc, char **argv) {\n    omp_init_lock(&GLOCK); omp_init_lock(&PLOCK);\n    if (getenv(\"SEG_T\")) TT = atoi(getenv(\"SEG_T\"));")
i0 = s.index("    size_t pruned = 0, tested = 0; int minbest = CMAX; long long emptyAt = -1; size_t lastrep = 0;")
i1 = s.index("    printf(\"functions kept %zu, steps %zu, pruned %zu, least best credit %d, largest depth %d")
newloop = open(W + "profauto8_loop.txt", encoding="utf-8").read()
s = s[:i0] + newloop + s[i1:]
open(W + "profauto8.cpp", "w", encoding="utf-8").write(s)
print("written profauto8.cpp")
