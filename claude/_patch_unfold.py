# PROF_UNFOLD=D: after the search has closed, read D more letters from every function that was not removed and keep,
# level by level, the minimal functions (same rule as in the search, but every context has at least as many letters
# as the level).  Every word w = u c with |c| = D has f_u >= some kept function m, hence f_w >= step(m, c), which is
# one of the functions of level D or at least as good as one of them.  These functions are much higher than the
# kept ones (D letters of credit) and are the ones to use in the closing tests.  The dump then contains level D only.
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
t = open(W + "profauto9_loop.txt", encoding="utf-8").read()
assert "PROF_UNFOLD" not in t
anchor = "    if (getenv(\"PROF_FLATRESET\") && pq.empty() && emptyAt < 0) {"
assert t.count(anchor) == 1
code = r'''    if (getenv("PROF_UNFOLD") && pq.empty() && emptyAt < 0) { int D = atoi(getenv("PROF_UNFOLD")); double tu = nowsec();
        std::vector<Node> cur; for (size_t f = 0; f < nodes.size(); f++) if (!dead[f]) cur.push_back(nodes[f]);
        printf("unfolding %d letters from %zu functions%c", D, cur.size(), 10); fflush(stdout); bool bad = false;
        for (int lev = 1; lev <= D && !bad; lev++) {
            std::vector<std::vector<Node> > outs(cur.size()); int nbad = 0;
            #pragma omp parallel for schedule(dynamic, 4) reduction(+:nbad)
            for (long long i = 0; i < (long long)cur.size(); i++) { const Node &c = cur[i];
                for (int l = 0; l < NL; l++) { if (!tight(c.ctx.data(), (int)c.ctx.size(), l)) continue; Node nn; step(c, l, nn); compact(nn); sig_of(nn); nn.tag = (c.tag + LG(l)) % 3; nn.depth = c.depth + 1; nn.parent = -1; nn.letter = l;
                    if (bestof(nn) == NOV) { nbad++; continue; }
                    int dep = depof(nn); int want = std::min(lev, (int)nn.ctx.size()); if (dep < want) dep = want; nn.ctx.resize(dep); outs[i].push_back(nn); } }
            if (nbad) { printf("unfolding: %d functions became empty at level %d%c", nbad, lev, 10); bad = true; break; }
            std::vector<Node *> all; for (auto &v : outs) for (Node &nn : v) all.push_back(&nn);
            std::sort(all.begin(), all.end(), [](const Node *x, const Node *y) { if (x->ctx.size() != y->ctx.size()) return x->ctx.size() < y->ctx.size(); if (x->nst != y->nst) return x->nst < y->nst; return x->bestc < y->bestc; });
            std::vector<Node> nxt; std::unordered_map<std::string, std::vector<int> > idx;
            for (Node *pn : all) { Node &nn = *pn; bool red = false; int n = (int)nn.ctx.size();
                for (int d = std::min(lev, n); d <= n && !red; d++) { auto it = idx.find(ctxkey(nn.ctx, d, nn.tag)); if (it == idx.end()) continue; for (int g : it->second) if (leq(nxt[g], nn)) { red = true; break; } }
                if (red) continue; idx[ctxkey(nn.ctx, n, nn.tag)].push_back((int)nxt.size()); nxt.push_back(nn); }
            int mn = 1000; for (auto &nn : nxt) mn = std::min(mn, bestof(nn));
            printf("  level %d: children %zu, minimal %zu, least best credit %d, %.0f s%c", lev, all.size(), nxt.size(), mn, nowsec() - tu, 10); fflush(stdout);
            cur.swap(nxt); }
        if (!bad) { nodes.swap(cur); dead.assign(nodes.size(), 0); done.assign(nodes.size(), 1); } }
'''
t = t.replace(anchor, code + anchor)
open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
print("loop patched: PROF_UNFOLD")
