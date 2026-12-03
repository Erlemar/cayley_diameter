W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
t = open(W + "profauto9_loop.txt", encoding="utf-8").read()
if "PROF_FLATRESET" not in t:
    add = r'''    if (getenv("PROF_FLATRESET") && pq.empty() && emptyAt < 0) {      // does a long run of the letter (1;1) reset every kept function?
        int K = atoi(getenv("PROF_FLATRESET")); const int FL = 1;
        std::vector<Node> per; { Node cur = nodes[0]; for (int t = 0; t < K + 6; t++) { Node nx; step(cur, FL, nx); cur = nx; if (t >= K) per.push_back(cur); } }
        size_t okc = 0, badc = 0, deadc = 0, total = 0; std::vector<int> badlist;
        #pragma omp parallel for schedule(dynamic, 4) reduction(+:okc,badc,deadc,total)
        for (long long id = 0; id < (long long)nodes.size(); id++) { if (dead[id]) continue; total++;
            Node cur = nodes[id]; bool alive = true;
            for (int t = 0; t < K && alive; t++) { if (!tight(cur.ctx.data(), (int)cur.ctx.size(), FL)) { alive = false; break; } Node nx; step(cur, FL, nx); if (bestof(nx) == NOV) { alive = false; break; } cur = nx; }
            if (!alive) { deadc++; continue; }
            bool ok = false; for (size_t j = 0; j < per.size() && !ok; j++) if (leq(per[j], cur)) ok = true;
            if (ok) okc++; else { badc++;
                #pragma omp critical(badlist)
                { if (badlist.size() < 10) badlist.push_back((int)id); } } }
        printf("flat reset after %d letters (1;1): kept functions %zu, at least one of the six periodic functions %zu, not %zu, no tight continuation or dead %zu%c", K, total, okc, badc, deadc, 10);
        for (int id : badlist) { std::vector<int> w = word_of(id); printf("   not reset: word "); for (int x : w) printf("%d", x); printf("%c", 10); }
    }
'''
    marker = "    printf(\"expanded %zu, dropped while waiting %zu, still waiting %zu%c\", expanded, killed, pq.size(), 10);"
    assert t.count(marker) == 1
    t = t.replace(marker, add + marker)
    open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
    print("loop extended with the flat reset test")
