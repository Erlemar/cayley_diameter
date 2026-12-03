# Two changes to the removal rule, so that the check-and-repair loop ends:
# (1) a new function does not remove one of its own ancestors (the ancestor's subtree would go with it, the new
#     function included, and the same failure would come back for ever);
# (2) a function that is added by the repair is protected: it is never removed, and it is a root of its own (the
#     removal of the function it was a child of does not remove it).  Every round with a failure adds at least one
#     protected function, so the loop ends.
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
t = open(W + "profauto9_loop.txt", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global t
    assert t.count(old) == cnt, (t.count(old), old[:100])
    t = t.replace(old, new)
rep("    auto deadanc = [&](int id) -> bool {",
    "    std::vector<char> prot(nodes.size(), 0);      // protected functions (added by the repair)\n"
    "    auto isanc = [&](int o, int id) -> bool { int p = nodes[id].parent; int steps = 0; while (p >= 0) { if (p == o) return true; p = nodes[p].parent; if (++steps > 100000) break; } return false; };\n"
    "    auto deadanc = [&](int id) -> bool {")
rep("for (int o : it->second) if (!dead[o] && (BACKSUB || !done[o]) && leq(nodes[id], nodes[o])) { dead[o] = 1; if (done[o]) killedx++; else killed++; } }",
    "for (int o : it->second) if (!dead[o] && (BACKSUB || !done[o]) && !(o < (int)prot.size() && prot[o]) && leq(nodes[id], nodes[o]) && !isanc(o, id)) { dead[o] = 1; if (done[o]) killedx++; else killed++; } }", 2)
rep("nn.parent = hh; nn.letter = l; nn.depth = nodes[hh].depth + 1; int best = bestof(nn); nn.ctx.resize(dep); int id = (int)nodes.size(); nodes.push_back(nn); dead.push_back(0); done.push_back(0);\n                std::string key = ctxkey(nodes[id].ctx, dep, nodes[id].tag); byctx[key].push_back(id);",
    "nn.parent = -1; nn.letter = l; nn.depth = nodes[hh].depth + 1; int best = bestof(nn); nn.ctx.resize(dep); int id = (int)nodes.size(); nodes.push_back(nn); dead.push_back(0); done.push_back(0); prot.resize(nodes.size(), 0); prot[id] = 1;\n                std::string key = ctxkey(nodes[id].ctx, dep, nodes[id].tag); byctx[key].push_back(id);")
open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
print("loop patched: no removal of ancestors, protected repairs")
