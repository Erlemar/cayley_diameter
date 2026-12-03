"""Patch thin4.cpp in place: after the value iteration with lookahead, mark the pairs (configuration, queue) that can
really occur in a play from the start, and count those with a finite value (to tell real safe states from pairs
that cannot occur)."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
BS = chr(92)
s = open(W + "thin4.cpp", encoding="utf-8").read()
old = "    int worststart = 0;"
assert s.count(old) == 1
new = (
"    if (LOOK >= 1) {\n"
"        std::vector<unsigned char> seen(N * QN, 0); std::vector<size_t> st;\n"
"        for (size_t q = 0; q < QN; q++) if (qok[q]) { seen[(size_t)start * QN + q] = 1; st.push_back((size_t)start * QN + q); }\n"
"        size_t reach = 0, reachfin = 0, reachA = 0; size_t example = (size_t)-1;\n"
"        while (!st.empty()) {\n"
"            size_t x = st.back(); st.pop_back(); size_t i = x / QN, q = x % QN; reach++;\n"
"            // player: moves and drops keep the queue\n"
"            for (int sx : mv_succ[i]) { size_t y = (size_t)sx * QN + q; if (!seen[y]) { seen[y] = 1; st.push_back(y); } }\n"
"            for (int sx : dr_succ[i]) { size_t y = (size_t)sx * QN + q; if (!seen[y]) { seen[y] = 1; st.push_back(y); } }\n"
"            // the next letter enters (if this is a place to stop)\n"
"            int l1 = (int)(q / Q1); size_t rest = q % Q1; int last = (int)(q % 6); int sx = let_succ[i * 6 + l1];\n"
"            if (sx == -3) continue;\n"
"            reachA++; if (vA[x] < INF) { reachfin++; if (example == (size_t)-1) example = x; }\n"
"            if (sx < 0) continue;\n"
"            for (int l3 = 0; l3 < 6; l3++) { if (!tightq(last, l3)) continue;\n"
"                if (BLOCKFREE && LOOK >= 2) { int pl = (int)((q / 6) % 6); if (last % 3 == 0 && l3 % 3 == 0 && pl / 3 == last / 3 && last / 3 == l3 / 3) continue; }\n"
"                size_t y = (size_t)sx * QN + rest * 6 + l3; if (!seen[y]) { seen[y] = 1; st.push_back(y); } }\n"
"        }\n"
"        printf(\"pairs that occur in some play from the start: %zu; of them before a letter: %zu, with a finite value: %zu" + BS + "n\", reach, reachA, reachfin);\n"
"        if (example != (size_t)-1) { const Cfg &c = cfgs[example / QN]; printf(\"  example of a safe pair: value %d, window\", (int)vA[example]); for (int i = 0; i < c.n; i++) printf(\" %c%d\", c.ty[i] ? 108 : 82, (int)c.rk[i]); size_t q = example % QN; int d[8]; size_t t = q; for (int i = LOOK - 1; i >= 0; i--) { d[i] = (int)(t % 6); t /= 6; } printf(\"  queue\"); for (int i = 0; i < LOOK; i++) printf(\" %d;%d\", d[i] / 3 + 1, d[i] % 3); printf(\"  last h %d" + BS + "n\", c.hprev & 3); }\n"
"    }\n")
s = s.replace(old, new + old)
open(W + "thin4.cpp", "w", encoding="utf-8").write(s)
print("patched thin4.cpp (reachability)")
