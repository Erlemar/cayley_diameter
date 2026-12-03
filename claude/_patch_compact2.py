import re
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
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
left = [l for l in t.split("\n") if re.search(r"\.f\b", l)]
assert not left, left[:3]
open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
print("loop file patched: compact functions")
