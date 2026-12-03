"""Builds laplearn2.cpp from laplearn.cpp: start from an existing Y, and a forced mode for words that have no run
within Y (the cut is put in front of the word; random continuations; the run of the full model is added to Y)."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "laplearn.cpp", encoding="utf-8").read()
BS = chr(92)


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old)
    s = s.replace(old, new)


rep("    int FREE = argc > 15 ? atoi(argv[15]) : 4; int BGEA = argc > 16 ? atoi(argv[16]) : 1; long long report = argc > 17 ? atoll(argv[17]) : 200;",
    "    int FREE = argc > 15 ? atoi(argv[15]) : 4; int BGEA = argc > 16 ? atoi(argv[16]) : 1; long long report = argc > 17 ? atoll(argv[17]) : 200;\n"
    "    const char *yin = (argc > 18 && strcmp(argv[18], \"-\") != 0) ? argv[18] : nullptr;      // Y to start from\n"
    "    const char *wordfile = (argc > 19 && strcmp(argv[19], \"-\") != 0) ? argv[19] : nullptr;  // forced mode: words (digits), one per line\n"
    "    int TRIES = argc > 20 ? atoi(argv[20]) : 30;")
rep("    long long ysize = 0, inside = 0, grown = 0, nolap = 0, added_batch = 0, inside_batch = 0, nolap_batch = 0, cuts_in = 0, cuts_tot = 0;\n    std::vector<std::vector<int> > S;\n",
    "    long long ysize = 0, inside = 0, grown = 0, nolap = 0, added_batch = 0, inside_batch = 0, nolap_batch = 0, cuts_in = 0, cuts_tot = 0;\n"
    "    std::vector<std::vector<int> > S;\n"
    "    if (yin) { FILE *fy = fopen(yin, \"r\"); char line[256];\n"
    "        while (fy && fgets(line, sizeof(line), fy)) { Cfg c; for (char *p = line; p[0] && p[1] && p[0] != 10; p += 2) { unsigned v; sscanf(p, \"%2x\", &v); c.push_back((char)v); }\n"
    "            if (c.empty()) continue; int x = get_id(c); if (!inY[x]) { inY[x] = 1; ysize++; } }\n"
    "        if (fy) fclose(fy); printf(\"Y read: %lld configurations" + BS + "n\", ysize); }\n"
    "    if (wordfile) {\n"
    "        FILE *fw = fopen(wordfile, \"r\"); char line[1024]; long long nw = 0, fixed = 0, already = 0, hopeless = 0, y0 = ysize;\n"
    "        while (fw && fgets(line, sizeof(line), fw)) {\n"
    "            std::vector<int> pre; for (char *p = line; *p >= 48 && *p <= 53; p++) pre.push_back(*p - 48);\n"
    "            if (pre.empty()) continue; nw++;\n"
    "            // is the word still without a run within Y?\n"
    "            { std::vector<int> cur(1, c0), nx; bool alive = true;\n"
    "              for (size_t t = 0; t < pre.size() && alive; t++) { step(cur, pre[t], nx); if ((int)t >= FREE) { std::vector<int> f; for (int x : nx) if (inY[x]) f.push_back(x); nx.swap(f); } cur.swap(nx); if (cur.empty()) alive = false; }\n"
    "              if (alive) { already++; continue; } }\n"
    "            bool ok = false;\n"
    "            for (int tr = 0; tr < TRIES && !ok; tr++) {\n"
    "                int extra = amin + (int)(rng() % (unsigned)(amax - amin + 1)); std::vector<int> w = pre;\n"
    "                while ((int)w.size() < (int)pre.size() + extra) { int c = rng() % 6; if (tightL(w.back(), c)) w.push_back(c); }\n"
    "                int sg = 0; for (int x : w) sg += x % 3; if (sg % 3 != BMOD || !tightL(w.back(), w[0])) continue;\n"
    "                int a = (int)w.size(); S.assign(a + 1, std::vector<int>()); S[0].push_back(c0); bool alive = true;\n"
    "                for (int t = 0; t < a && alive; t++) { step(S[t], w[t], S[t + 1]); if (S[t + 1].empty()) alive = false; }\n"
    "                if (!alive) continue;\n"
    "                int tgt = -1; for (int x : S[a]) if (completable(x)) { if (tgt < 0 || (inY[x] && !inY[tgt])) tgt = x; }\n"
    "                if (tgt < 0) continue;\n"
    "                ok = true;\n"
    "                for (int t = a; t >= 1; t--) {\n"
    "                    if (t > FREE && !inY[tgt]) { inY[tgt] = 1; ysize++; }\n"
    "                    int best = -1; std::vector<int> one(1), nx;\n"
    "                    for (int c : S[t - 1]) { if (best >= 0 && !inY[c]) continue; one[0] = c; step(one, w[t - 1], nx); if (std::binary_search(nx.begin(), nx.end(), tgt)) { best = c; if (inY[c]) break; } }\n"
    "                    tgt = best; if (tgt < 0) break;\n"
    "                }\n"
    "            }\n"
    "            if (ok) fixed++; else hopeless++;\n"
    "        }\n"
    "        if (fw) fclose(fw);\n"
    "        printf(\"forced words %lld: already fine %lld, run added %lld, no lap found from that cut %lld; Y grew from %lld to %lld" + BS + "n\", nw, already, fixed, hopeless, y0, ysize);\n"
    "    }\n")
rep("usage: laplearn BMOD", "usage: laplearn2 BMOD", 2)
rep("[FREE=4] [BGEA=1] [report=200]", "[FREE=4] [BGEA=1] [report=200] [Yin] [wordfile] [TRIES=30]")
open(W + "laplearn2.cpp", "w", encoding="utf-8").write(s)
print("written laplearn2.cpp")
