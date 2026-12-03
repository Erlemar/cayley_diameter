# PROF_MEET=D: instead of an antichain of functions, keep ONE function for every context of D letters (and every
# tag): the pointwise minimum, on the common states, of the functions of all words with this context.  States with
# more than D rows are dropped.  Iterate F[c'] = min(F[c'], step(F[c], l)) until nothing changes.  By induction every
# word w has f_w >= F[context(w)], so if no F is empty every word can be read, and the closing tests only have to be
# made for these few functions.  Words shorter than D keep their own exact function.
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
assert "PROF_MEET" not in s
anchor = "    { Node n0; n0.f[0] = C0;"
assert s.count(anchor) == 1
a = s.index(anchor); b = s.index("\n", a) + 1      # end of the line that creates the root
code = r'''    if (getenv("PROF_MEET")) { int D = atoi(getenv("PROF_MEET")); double tstart = nowsec();
        std::map<std::string, Node> F; std::vector<std::string> wl; std::set<std::string> inq;
        auto keyof = [&](const std::vector<int> &ctx, int tag) { std::string k; k += (char)(48 + (TAGS ? tag : 0)); for (size_t i = 0; i < ctx.size() && (int)i < D; i++) k += (char)(48 + ctx[i]); return k; };
        auto trunc = [&](Node &nn) { for (auto it = nn.f.begin(); it != nn.f.end(); ) { int r = (int)((u64)it->first & 15); if (r > D) it = nn.f.erase(it); else ++it; } if ((int)nn.ctx.size() > D) nn.ctx.resize(D); };
        auto meet = [&](Node &x, const Node &y) -> bool { bool ch = false;
            for (auto it = x.f.begin(); it != x.f.end(); ) { auto jt = y.f.find(it->first); if (jt == y.f.end()) { it = x.f.erase(it); ch = true; } else { if (jt->second < it->second) { it->second = jt->second; ch = true; } ++it; } }
            for (int i = 0; i < NV; i++) if (y.V[i] < x.V[i]) { x.V[i] = y.V[i]; ch = true; }
            for (int i = 0; i < NV1; i++) if (y.V1[i] < x.V1[i]) { x.V1[i] = y.V1[i]; ch = true; }
            return ch; };
        auto bestof2 = [&](const Node &nn) { int best = NOV; for (auto &e : nn.f) if (e.second > best) best = e.second; for (int i = 0; i < NV; i++) if (nn.V[i] > best) best = nn.V[i]; for (int i = 0; i < NV1; i++) if (nn.V1[i] > best) best = nn.V1[i]; return best; };
        { Node n0 = nodes[0]; std::string k0 = keyof(n0.ctx, 0); F[k0] = n0; wl.push_back(k0); }
        long long steps = 0, updates = 0; int rounds = 0; std::string deadkey; int deadl = -1;
        while (!wl.empty() && deadkey.empty()) { rounds++; std::vector<std::string> cur; cur.swap(wl); inq.clear();
            std::vector<std::vector<Node> > outs(cur.size()); std::vector<const Node *> srcs(cur.size()); for (size_t i = 0; i < cur.size(); i++) srcs[i] = &F[cur[i]];
            #pragma omp parallel for schedule(dynamic, 1)
            for (long long i = 0; i < (long long)cur.size(); i++) { const Node &c = *srcs[i];
                for (int l = 0; l < NL; l++) { if (!tight(c.ctx.data(), (int)c.ctx.size(), l)) continue; Node nn; step(c, l, nn); nn.tag = (c.tag + LG(l)) % 3; nn.depth = c.depth + 1; nn.letter = l; trunc(nn); outs[i].push_back(nn); } }
            for (size_t i = 0; i < cur.size() && deadkey.empty(); i++) for (Node &nn : outs[i]) { steps++; std::string k2 = keyof(nn.ctx, nn.tag); auto it = F.find(k2); bool ch;
                if (it == F.end()) { F[k2] = nn; ch = true; it = F.find(k2); } else ch = meet(it->second, nn);
                if (ch) { updates++; if (bestof2(it->second) == NOV) { deadkey = k2; deadl = nn.letter; break; } if (!inq.count(k2)) { inq.insert(k2); wl.push_back(k2); } } }
            if (verbose) { int mn = CMAX + 1; size_t st = 0; for (auto &e : F) { int bb = bestof2(e.second); if (bb < mn) mn = bb; st += e.second.f.size(); } printf("  round %d: contexts %zu, to do %zu, steps %lld, updates %lld, least best credit %d, states %zu, %.0f s%c", rounds, F.size(), wl.size(), steps, updates, mn, st, nowsec() - tstart, 10); fflush(stdout); } }
        if (!deadkey.empty()) { printf("MEET: the function of the context %s (tag, then letters, newest first) became empty%cRESULT: the minimum over contexts of %d letters is too weak%c", deadkey.c_str(), 10, D, 10); return 0; }
        int mn = CMAX + 1; for (auto &e : F) { int bb = bestof2(e.second); if (bb < mn) mn = bb; }
        printf("MEET: contexts %zu, steps %lld, updates %lld, rounds %d, least best credit %d%c", F.size(), steps, updates, rounds, mn, 10);
        if (getenv("PROF_DUMP")) { FILE *fo = fopen(getenv("PROF_DUMP"), "w");
            for (auto &en : F) { const Node &o = en.second; fprintf(fo, "%d ", o.tag); if (o.ctx.empty()) fprintf(fo, "-"); for (int x : o.ctx) fprintf(fo, "%d", x); fprintf(fo, " %d", o.depth);
                for (auto &e : o.f) { if (getenv("PROF_DUMPCLEAN") && dirtof(e.first)) continue; int p[12], tr[12]; int r = sunkey(e.first, p, tr); fprintf(fo, " "); if (r == 0) fprintf(fo, "="); for (int i = 0; i < r; i++) { fprintf(fo, "%d", p[i]); if (tr[i] >= 0) fprintf(fo, "%d", tr[i]); else fprintf(fo, "-"); } if (dirtof(e.first)) fprintf(fo, "~%llx", (unsigned long long)dirtof(e.first)); fprintf(fo, ":%d", e.second); }
                for (int x = 0; x < NL; x++) for (int y = 0; y < NL; y++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) if (o.V[vidx(x, y, a, b)] != NOV) fprintf(fo, " V%d%d%d%d:%d", x, y, a, b, (int)o.V[vidx(x, y, a, b)]);
                for (int x = 0; x < NL; x++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) if (o.V1[widx(x, a, b)] != NOV) fprintf(fo, " W%d%d%d:%d", x, a, b, (int)o.V1[widx(x, a, b)]);
                fprintf(fo, "%c", 10); }
            fclose(fo); }
        printf("RESULT: closed. Every word can be read (one function for every context of %d letters)%c", D, 10); return 0; }
'''
s = s[:b] + code + s[b:]
if "#include <map>" not in s:
    s = s.replace("#include <set>", "#include <set>\n#include <map>", 1)
open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
print("patched: PROF_MEET")
