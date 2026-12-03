# PROF_VERIFY=1: after the search has closed, check the invariant directly: every child of every function that was
# not removed is at least as good as some function that was not removed (with a context that is a beginning of its
# own).  Together with the start function being kept this proves that every word can be read, whatever the
# bookkeeping of the search did.
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
t = open(W + "profauto9_loop.txt", encoding="utf-8").read()
assert "PROF_VERIFY" not in t
anchor = "    if (getenv(\"PROF_UNFOLD\") && pq.empty() && emptyAt < 0) {"
assert t.count(anchor) == 1
code = r'''    if (getenv("PROF_VERIFY") && pq.empty() && emptyAt < 0) { long long vbad = 0, vtot = 0, vempty = 0; double tv = nowsec();
        std::vector<int> al; for (size_t f = 0; f < nodes.size(); f++) if (!dead[f]) al.push_back((int)f);
        #pragma omp parallel for schedule(dynamic, 8) reduction(+:vbad,vtot,vempty)
        for (long long i = 0; i < (long long)al.size(); i++) { const Node &c = nodes[al[i]];
            for (int l = 0; l < NL; l++) { if (!tight(c.ctx.data(), (int)c.ctx.size(), l)) continue; Node nn; step(c, l, nn); compact(nn); sig_of(nn); nn.tag = (c.tag + LG(l)) % 3; vtot++;
                if (bestof(nn) == NOV) { vempty++; continue; }
                int dep = depof(nn); bool dm = false;
                for (int d = std::min(MINDEP, (int)nn.ctx.size()); d <= dep && !dm; d++) { auto it = byctx.find(ctxkey(nn.ctx, d, nn.tag)); if (it == byctx.end()) continue; for (int id : it->second) if (!dead[id] && leq(nodes[id], nn)) { dm = true; break; } }
                if (!dm) vbad++; } }
        printf("verification: %zu functions not removed (start function kept: %s), %lld children, empty %lld, not above a function that was not removed: %lld, %.0f s%c", al.size(), dead[0] ? "NO" : "yes", vtot, vempty, vbad, nowsec() - tv, 10); fflush(stdout); }
'''
t = t.replace(anchor, code + anchor)
open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
print("loop patched: PROF_VERIFY")
