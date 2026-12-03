W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)
assert "struct ST" not in s
rep("struct Node { Func f; signed char V[NV]; signed char V1[NV1]; std::vector<int> ctx; int parent, letter, depth, tag; int nst = 0, bestc = 0; u64 bloom = 0; };",
    "// compact form of a function: its states sorted by key (11 bytes each); kept nodes hold this form and an empty map\n"
    "#pragma pack(push, 1)\nstruct ST { u64 lo; unsigned short hi; signed char cr; };\n#pragma pack(pop)\n"
    "struct Node { Func f; std::vector<ST> fv; signed char V[NV]; signed char V1[NV1]; std::vector<int> ctx; int parent, letter, depth, tag; int nst = 0, bestc = 0; u64 bloom = 0; };\n"
    "static void compact(Node &nd) { nd.fv.clear(); nd.fv.reserve(nd.f.size()); for (auto &e : nd.f) { ST x; x.lo = (u64)e.first; x.hi = (unsigned short)dirtof(e.first); x.cr = (signed char)e.second; nd.fv.push_back(x); }\n"
    "    std::sort(nd.fv.begin(), nd.fv.end(), [](const ST &a, const ST &b) { return a.lo < b.lo || (a.lo == b.lo && a.hi < b.hi); }); Func().swap(nd.f); }")
rep("static void sig_of(Node &nd) { nd.nst = (int)nd.f.size(); int b = -1000; u64 bl = 0; H128 hh; for (auto &e : nd.f) { if (e.second > b) b = e.second; bl |= 1ULL << (hh(e.first) & 63); } nd.bestc = b; nd.bloom = bl; }",
    "static void sig_of(Node &nd) { nd.nst = (int)nd.fv.size(); int b = -1000; u64 bl = 0; H128 hh; for (auto &x : nd.fv) { if (x.cr > b) b = x.cr; bl |= 1ULL << (hh(withdirt(x.lo, x.hi)) & 63); } nd.bestc = b; nd.bloom = bl; }")
# step reads from the map or from the compact form
rep("    // standard states\n    for (auto &e : nd.f) { int p[12], tr[12]; int r = sunkey(e.first, p, tr); if (r + 1 > RMAX || r + 1 > n) continue;",
    "    // standard states (from the map, or from the compact form of a kept node)\n"
    "    Func tmpf; const Func *src = &nd.f; if (nd.f.empty() && !nd.fv.empty()) { tmpf.reserve(nd.fv.size() * 2); for (auto &x : nd.fv) tmpf[withdirt(x.lo, x.hi)] = x.cr; src = &tmpf; }\n"
    "    for (auto &e : *src) { int p[12], tr[12]; int r = sunkey(e.first, p, tr); if (r + 1 > RMAX || r + 1 > n) continue;")
# dump and the debug print use the compact form
rep("            for (auto &e : o.f) { if (getenv(\"PROF_DUMPCLEAN\") && dirtof(e.first)) continue; int p[12], tr[12]; int r = sunkey(e.first, p, tr);",
    "            for (auto &x : o.fv) { std::pair<u128, int> e(withdirt(x.lo, x.hi), x.cr); if (getenv(\"PROF_DUMPCLEAN\") && dirtof(e.first)) continue; int p[12], tr[12]; int r = sunkey(e.first, p, tr);")
rep("printf(\"deep %zu depth %d states %zu word \", f, nodes[f].depth, nodes[f].f.size());", "printf(\"deep %zu depth %d states %zu word \", f, nodes[f].depth, nodes[f].fv.size());")
open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
t = open(W + "profauto9_loop.txt", encoding="utf-8").read()
def rept(old, new, cnt=1):
    global t
    assert t.count(old) == cnt, (t.count(old), old[:110])
    t = t.replace(old, new)
rept("        for (auto &e : o.f) { auto it2 = nn.f.find(e.first); if (it2 == nn.f.end() || it2->second < e.second) return false; }",
     "        { size_t j = 0, nj = nn.fv.size(); for (const ST &x : o.fv) { while (j < nj && (nn.fv[j].lo < x.lo || (nn.fv[j].lo == x.lo && nn.fv[j].hi < x.hi))) j++; if (j == nj || nn.fv[j].lo != x.lo || nn.fv[j].hi != x.hi || nn.fv[j].cr < x.cr) return false; } }")
rept("auto depof = [&](const Node &nn) { int dep = MINDEP; for (auto &e : nn.f) { int r = (int)(e.first & 15); if (r > dep) dep = r; }", "auto depof = [&](const Node &nn) { int dep = MINDEP; for (auto &x : nn.fv) { int r = (int)(x.lo & 15); if (r > dep) dep = r; }")
rept("auto bestof = [&](const Node &nn) { int best = NOV; for (auto &e : nn.f) if (e.second > best) best = e.second;", "auto bestof = [&](const Node &nn) { int best = NOV; for (auto &x : nn.fv) if (x.cr > best) best = x.cr;")
rept("Node nn; step(nodes[hh], l, nn); sig_of(nn); s_tested++;", "Node nn; step(nodes[hh], l, nn); compact(nn); sig_of(nn); s_tested++;")
rept("std::vector<char> dead(1, 0), done(1, 0); sig_of(nodes[0]);", "std::vector<char> dead(1, 0), done(1, 0); compact(nodes[0]); sig_of(nodes[0]);")
t = t.replace("Node nx; step(cur, FL, nx); sig_of(nx); cur = nx; if (t >= K) per.push_back(cur); }", "Node nx; step(cur, FL, nx); compact(nx); sig_of(nx); cur = nx; if (t >= K) per.push_back(cur); }")
t = t.replace("Node nx; step(cur, FL, nx); sig_of(nx); if (bestof(nx) == NOV) { alive = false; break; } cur = nx; }", "Node nx; step(cur, FL, nx); compact(nx); sig_of(nx); if (bestof(nx) == NOV) { alive = false; break; } cur = nx; }")
assert ".f.find" not in t and "nn.f" not in t, [l for l in t.split("\n") if "nn.f" in l or ".f.find" in l][:3]
open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
print("patched: compact functions")
