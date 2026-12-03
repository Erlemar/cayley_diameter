# Backward subsumption with subtrees: a new kept function also removes the kept functions that are at least as good
# when these have already been expanded, and everything below a removed function is not expanded any more.
# Sound: every removed function o has a kept function k <= o (its remover), and the children of o are at least as
# good as the children of k, which are produced when k is expanded.  PROF_BACKSUB=0 switches it off.
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
t = open(W + "profauto9_loop.txt", encoding="utf-8").read()
assert "BACKSUB" not in t
def rep(old, new, cnt=1):
    global t
    assert t.count(old) == cnt, (t.count(old), old[:100])
    t = t.replace(old, new)
rep("    int ORDER = getenv(\"PROF_ORDER\") ? atoi(getenv(\"PROF_ORDER\")) : 1;",
    "    const int BACKSUB = getenv(\"PROF_BACKSUB\") ? atoi(getenv(\"PROF_BACKSUB\")) : 1; size_t killedx = 0, skippedsub = 0;\n"
    "    auto deadanc = [&](int id) -> bool { int p = nodes[id].parent; int steps = 0; while (p >= 0) { if (dead[p]) return true; p = nodes[p].parent; if (++steps > 100000) break; } return false; };\n"
    "    int ORDER = getenv(\"PROF_ORDER\") ? atoi(getenv(\"PROF_ORDER\")) : 1;")
rep("int id = pq.top().second; pq.pop(); if (dead[id] || done[id]) continue; done[id] = 1; batch.push_back(id); }",
    "int id = pq.top().second; pq.pop(); if (dead[id] || done[id]) continue; if (BACKSUB && deadanc(id)) { dead[id] = 1; skippedsub++; continue; } done[id] = 1; batch.push_back(id); }")
rep("            { auto it = byctx.find(key); if (it != byctx.end()) for (int o : it->second) if (!dead[o] && !done[o] && leq(nodes[id], nodes[o])) { dead[o] = 1; killed++; } }",
    "            { auto it = byctx.find(key); if (it != byctx.end()) for (int o : it->second) if (!dead[o] && (BACKSUB || !done[o]) && leq(nodes[id], nodes[o])) { dead[o] = 1; if (done[o]) killedx++; else killed++; } }")
rep("            { auto it = bypre.find(key); if (it != bypre.end()) for (int o : it->second) if (!dead[o] && !done[o] && leq(nodes[id], nodes[o])) { dead[o] = 1; killed++; } }",
    "            { auto it = bypre.find(key); if (it != bypre.end()) for (int o : it->second) if (!dead[o] && (BACKSUB || !done[o]) && leq(nodes[id], nodes[o])) { dead[o] = 1; if (done[o]) killedx++; else killed++; } }")
rep("printf(\"  expanded %zu, kept %zu, waiting %zu, dropped while waiting %zu, pruned %zu, least best credit %d, gadget searches %lld (arrangements %lld)%c\", expanded, nodes.size(), pq.size(), killed, pruned, minbest, gcalls, gnodes, 10);",
    "{ size_t alive = 0; for (size_t q = 0; q < nodes.size(); q++) if (!dead[q]) alive++; printf(\"  expanded %zu, kept %zu (not removed %zu), waiting %zu, dropped while waiting %zu, removed after expansion %zu, skipped below a removed one %zu, pruned %zu, least best credit %d, gadget searches %lld%c\", expanded, nodes.size(), alive, pq.size(), killed, killedx, skippedsub, pruned, minbest, gcalls, 10); }")
open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
print("loop patched: backward subsumption")
