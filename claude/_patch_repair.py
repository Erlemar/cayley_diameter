# After the search: (1) everything below a removed function counts as removed; (2) the invariant is checked on the
# functions that are left (every child is at least as good as one of them); (3) children that fail the check are
# added as new kept functions and the search goes on; this is repeated until the check passes.  The check is the
# proof that every word can be read, independent of the bookkeeping of the search.  PROF_VERIFY=0 switches it off.
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
t = open(W + "profauto9_loop.txt", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global t
    assert t.count(old) == cnt, (t.count(old), old[:100])
    t = t.replace(old, new)
# removed functions are not used to prune new ones
rep("for (size_t k = v.size(); k-- > 0; ) { int id = v[k]; if (id < from) break; if (leq(nodes[id], nn)) return true; } }",
    "for (size_t k = v.size(); k-- > 0; ) { int id = v[k]; if (id < from) break; if (dead[id]) continue; if (leq(nodes[id], nn)) return true; } }")
rep("    while (!pq.empty()) {\n", "    int vrounds = 0;\n  search_again:\n    while (!pq.empty()) {\n")
a = t.index("    if (getenv(\"PROF_VERIFY\") && pq.empty() && emptyAt < 0) {")
b = t.index("    if (getenv(\"PROF_UNFOLD\") && pq.empty() && emptyAt < 0) {")
code = r'''    if (!(getenv("PROF_VERIFY") && atoi(getenv("PROF_VERIFY")) == 0) && pq.empty() && emptyAt < 0 && nodes.size() <= maxF) { long long vtot = 0, vempty = 0; double tv = nowsec();
        for (size_t f = 0; f < nodes.size(); f++) if (!dead[f] && nodes[f].parent >= 0 && dead[nodes[f].parent]) dead[f] = 1;      // parents come before their children
        std::vector<int> al; for (size_t f = 0; f < nodes.size(); f++) if (!dead[f]) al.push_back((int)f);
        std::vector<std::pair<int, int> > viol;
        #pragma omp parallel for schedule(dynamic, 8) reduction(+:vtot,vempty)
        for (long long i = 0; i < (long long)al.size(); i++) { const Node &c = nodes[al[i]];
            for (int l = 0; l < NL; l++) { if (!tight(c.ctx.data(), (int)c.ctx.size(), l)) continue; Node nn; step(c, l, nn); compact(nn); sig_of(nn); nn.tag = (c.tag + LG(l)) % 3; vtot++;
                if (bestof(nn) == NOV) { vempty++; continue; }
                if (!dominated(nn, depof(nn), 0)) {
                    #pragma omp critical(viol)
                    viol.push_back(std::make_pair(al[i], l)); } } }
        printf("verification %d: %zu functions left (start function left: %s), %lld children, empty %lld, not above a function that is left: %zu, %.0f s%c", ++vrounds, al.size(), dead[0] ? "NO" : "yes", vtot, vempty, viol.size(), nowsec() - tv, 10); fflush(stdout);
        if (vempty > 0 || dead[0]) { printf("verification FAILED%c", 10); emptyAt = 0; }
        else if (!viol.empty() && vrounds < 200) {
            std::sort(viol.begin(), viol.end());
            for (auto &pr : viol) { int hh = pr.first, l = pr.second; Node nn; step(nodes[hh], l, nn); compact(nn); sig_of(nn); nn.tag = (nodes[hh].tag + LG(l)) % 3; int dep = depof(nn);
                if (dominated(nn, dep, 0)) continue;      // one of the functions added a moment ago is below it
                nn.parent = hh; nn.letter = l; nn.depth = nodes[hh].depth + 1; int best = bestof(nn); nn.ctx.resize(dep); int id = (int)nodes.size(); nodes.push_back(nn); dead.push_back(0); done.push_back(0);
                std::string key = ctxkey(nodes[id].ctx, dep, nodes[id].tag); byctx[key].push_back(id);
                for (int d = std::min(MINDEP, dep); d < dep; d++) bypre[ctxkey(nodes[id].ctx, d, nodes[id].tag)].push_back(id);
                pq.push(QI(std::make_pair(ORDER ? best : nodes[id].depth, ORDER ? nodes[id].depth : id), id)); }
            goto search_again; }
        else if (!viol.empty()) { printf("verification did not settle%c", 10); emptyAt = 0; } }
'''
t = t[:a] + code + t[b:]
open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
print("loop patched: verification with repair")
