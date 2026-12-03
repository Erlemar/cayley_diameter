W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
old = "    if (getenv(\"PROF_WORD\")) {\n"
new = ("    if (getenv(\"PROF_RATES\")) {      // all tight periodic words up to the given period: change of the best credit over the second half\n"
       "        if (argc < 6) { fprintf(stderr, \"usage: PROF_RATES=maxperiod profauto7 TW GMAX CR CMAX C0 [minletters=24]%c\", 10); return 1; }\n"
       "        TW = atoi(argv[1]); GMAX = atoi(argv[2]); CR = atoi(argv[3]); CMAX = atoi(argv[4]); C0 = atoi(argv[5]); int minlet = argc > 6 ? atoi(argv[6]) : 24; int maxP = atoi(getenv(\"PROF_RATES\"));\n"
       "        std::vector<std::vector<int> > words;\n"
       "        for (int P = 1; P <= maxP; P++) { std::vector<int> w(P, 0); long long tot = 1; for (int i = 0; i < P; i++) tot *= 6;\n"
       "            for (long long code = 0; code < tot; code++) { long long c = code; bool ok = true; for (int i = 0; i < P; i++) { w[i] = (int)(c % 6); c /= 6; if (!((ALPHA >> w[i]) & 1)) ok = false; } if (!ok) continue;\n"
       "                for (int i = 0; i < P && ok; i++) { int prev = w[(i + P - 1) % P], l = w[i]; if (!(LG(l) <= LH(prev) && LH(prev) <= LG(l) + LH(l))) ok = false; } if (!ok) continue;\n"
       "                bool canon = true; for (int sft = 1; sft < P && canon; sft++) { int cmp = 0; for (int i = 0; i < P; i++) { int x = w[(i + sft) % P]; if (x != w[i]) { cmp = x < w[i] ? -1 : 1; break; } } if (cmp < 0) canon = false; if (cmp == 0) canon = false; }\n"
       "                if (canon) words.push_back(w); } }\n"
       "        printf(\"periodic words up to period %d: %zu; zone %d, %d for a letter, cap %d, start %d%c\", maxP, words.size(), TW, CR, CMAX, C0, 10); fflush(stdout);\n"
       "        std::vector<int> d1(words.size(), 0), d2(words.size(), 0), dead(words.size(), 0);\n"
       "        #pragma omp parallel for schedule(dynamic, 1)\n"
       "        for (long long wi = 0; wi < (long long)words.size(); wi++) { const std::vector<int> &w = words[wi]; int P = (int)w.size(); int k1 = (minlet + P - 1) / P; int n1 = k1 * P, n2 = 2 * n1;\n"
       "            Node cur; cur.f[0] = C0; for (int i = 0; i < NV; i++) cur.V[i] = -1; for (int i = 0; i < NV1; i++) cur.V1[i] = -1; int b1 = -1, bmid = -1;\n"
       "            for (int t = 0; t < n2; t++) { Node nx; step(cur, w[t % P], nx); b1 = -1; for (auto &e : nx.f) if (e.second > b1) b1 = e.second; for (int i = 0; i < NV; i++) if (nx.V[i] > b1) b1 = nx.V[i]; for (int i = 0; i < NV1; i++) if (nx.V1[i] > b1) b1 = nx.V1[i];\n"
       "                if (b1 < 0) { dead[wi] = t + 1; break; } if (t + 1 == n1) bmid = b1; cur = nx; }\n"
       "            d1[wi] = bmid; d2[wi] = b1; }\n"
       "        int nneg = 0, nzero = 0; for (size_t wi = 0; wi < words.size(); wi++) { int P = (int)words[wi].size(); int k1 = (minlet + P - 1) / P; int dl = d2[wi] - d1[wi];\n"
       "            if (dead[wi] || dl <= 0) { if (dead[wi] || dl < 0) nneg++; else nzero++; printf(\"%s \", dead[wi] ? \"DEAD\" : (dl < 0 ? \"LOSES\" : \"zero\")); for (int x : words[wi]) printf(\"%d\", x); printf(\"  period %d, credit after %d letters %d, after %d letters %d%c\", P, k1 * P, d1[wi], 2 * k1 * P, d2[wi], 10); } }\n"
       "        printf(\"words that lose credit: %d, words with no gain: %d, of %zu%c\", nneg, nzero, words.size(), 10); return 0;\n"
       "    }\n"
       "    if (getenv(\"PROF_WORD\")) {\n")
assert s.count(old) == 1
if "PROF_RATES" not in s:
    s = s.replace(old, new)
    open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
    print("patched")
