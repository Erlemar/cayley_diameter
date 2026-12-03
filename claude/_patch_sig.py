W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)
if "sig_of" not in s:
    rep("struct Node { Func f; signed char V[NV]; signed char V1[NV1]; std::vector<int> ctx; int parent, letter, depth, tag; };",
        "struct Node { Func f; signed char V[NV]; signed char V1[NV1]; std::vector<int> ctx; int parent, letter, depth, tag; int nst = 0, bestc = 0; u64 bloom = 0; };\n"
        "// signature of a function for quick rejection in the domination test: number of states, best credit, a filter of the keys\n"
        "static void sig_of(Node &nd) { nd.nst = (int)nd.f.size(); int b = -1000; u64 bl = 0; H128 hh; for (auto &e : nd.f) { if (e.second > b) b = e.second; bl |= 1ULL << (hh(e.first) & 63); } nd.bestc = b; nd.bloom = bl; }")
    open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
t = open(W + "profauto9_loop.txt", encoding="utf-8").read()
def rept(old, new, cnt=1):
    global t
    assert t.count(old) == cnt, (t.count(old), old[:110])
    t = t.replace(old, new)
if "sig_of" not in t:
    rept("    auto leq = [&](const Node &o, const Node &nn) -> bool {\n        for (auto &e : o.f) {",
         "    auto leq = [&](const Node &o, const Node &nn) -> bool {\n        if (o.nst > nn.nst || o.bestc > nn.bestc || (o.bloom & ~nn.bloom)) return false;      // o needs all its states in nn, with at least its credits\n        for (auto &e : o.f) {")
    rept("                Node nn; step(nodes[hh], l, nn); s_tested++; nn.tag = (nodes[hh].tag + LG(l)) % 3;", "                Node nn; step(nodes[hh], l, nn); sig_of(nn); s_tested++; nn.tag = (nodes[hh].tag + LG(l)) % 3;")
    rept("    std::vector<char> dead(1, 0), done(1, 0);", "    std::vector<char> dead(1, 0), done(1, 0); sig_of(nodes[0]);")
    # the flat reset test compares against freshly stepped nodes: give them signatures too
    t = t.replace("Node nx; step(cur, FL, nx); cur = nx; if (t >= K) per.push_back(cur); }", "Node nx; step(cur, FL, nx); sig_of(nx); cur = nx; if (t >= K) per.push_back(cur); }")
    t = t.replace("Node nx; step(cur, FL, nx); if (bestof(nx) == NOV) { alive = false; break; } cur = nx; }", "Node nx; step(cur, FL, nx); sig_of(nx); if (bestof(nx) == NOV) { alive = false; break; } cur = nx; }")
    open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
print("patched: signatures for the domination test")
