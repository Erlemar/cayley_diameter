"""Patch thin4.cpp in place: advice.  The player knows a regular property of the letters still to come, kept by a
small automaton that reads the word backwards: alpha(l w) = delta(l, alpha(w)).  When the adversary plays the letter l
it also chooses the advice alpha' for what follows, with delta(l, alpha') equal to the advice the player holds.
Schemes (argument ADV, with LOOK = 0):
  1  k = number of letters with h = 1 before the next letter with h = 2, capped at 3
  2  k mod 2          3  k mod 3
  4  (k mod 2, sum of the gaps up to and including that needy letter mod 3)
  5  (k mod 3, the same sum mod 3)
  6  (min(k, 3), the same sum mod 3)
  7  the h of the next two letters (as lookahead 2 on h only)
"""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
BS = chr(92)
s = open(W + "thin4.cpp", encoding="utf-8").read()
a = s.index("    const int INF = 255;")
new = (
"    int ADV = argc > 10 ? atoi(argv[10]) : 0;\n"
"    if (ADV) {\n"
"        const int INF2 = 255;\n"
"        // advice values and the backward transition delta(letter, alpha') -> alpha\n"
"        int NA = 1; std::vector<int> delta;       // delta[l * NA + alpha'] = alpha, -1 if impossible\n"
"        auto build = [&]() {\n"
"            if (ADV == 1) NA = 4; else if (ADV == 2) NA = 2; else if (ADV == 3) NA = 3; else if (ADV == 4) NA = 6; else if (ADV == 5) NA = 9; else if (ADV == 6) NA = 12; else if (ADV == 7) NA = 4;\n"
"            delta.assign(6 * NA, -1);\n"
"            for (int l = 0; l < 6; l++) for (int ap = 0; ap < NA; ap++) {\n"
"                int h = l / 3 + 1, g = l % 3; int al = -1;\n"
"                if (ADV == 1) al = (h == 2) ? 0 : std::min(ap + 1, 3);\n"
"                else if (ADV == 2) al = (h == 2) ? 0 : (ap + 1) % 2;\n"
"                else if (ADV == 3) al = (h == 2) ? 0 : (ap + 1) % 3;\n"
"                else if (ADV == 4 || ADV == 5 || ADV == 6) { int M = ADV == 4 ? 2 : (ADV == 5 ? 3 : 4); int k = ap / 3, sg = ap % 3;\n"
"                    if (h == 2) al = 0 * 3 + g % 3;              // the needy letter itself: k = 0, sum = its own gap (any alpha' may follow)\n"
"                    else { int k2 = ADV == 6 ? std::min(k + 1, 3) : (k + 1) % M; al = k2 * 3 + (sg + g) % 3; } }\n"
"                else if (ADV == 7) { al = (h - 1) * 2 + (ap / 2); }          // alpha = (h of next, h of the one after)\n"
"                delta[l * NA + ap] = al;\n"
"            }\n"
"        };\n"
"        build();\n"
"        std::vector<unsigned char> vA(N * NA, 0), vP(N * NA, 0);\n"
"        std::vector<int> order(N); for (size_t i = 0; i < N; i++) order[i] = (int)i;\n"
"        std::vector<int> wt(N);\n"
"        for (size_t i = 0; i < N; i++) { const Cfg &c = cfgs[i]; int inv = 0; for (int x = 0; x < c.n; x++) for (int y = x + 1; y < c.n; y++) if (c.rk[x] > c.rk[y]) inv++; wt[i] = c.n * 200 + inv; }\n"
"        std::sort(order.begin(), order.end(), [&](int x, int y) { return wt[x] < wt[y]; });\n"
"        for (int iter = 1; iter <= 100000; iter++) {\n"
"            bool ch = false;\n"
"            for (size_t i = 0; i < N; i++) for (int al = 0; al < NA; al++) {\n"
"                int worst = 0;\n"
"                for (int l = 0; l < 6; l++) { int sx = let_succ[i * 6 + l]; if (sx == -1) continue;\n"
"                    for (int ap = 0; ap < NA; ap++) { if (delta[l * NA + ap] != al) continue; int need;\n"
"                        if (sx == -2 || sx == -3) need = INF2; else { int v = vP[(size_t)sx * NA + ap]; int cr = CR + LAM * (1 - l % 3); need = v > CMAX ? INF2 : std::max(0, v - cr); }\n"
"                        if (need > worst) worst = need; } }\n"
"                if (worst != vA[i * NA + al]) { vA[i * NA + al] = (unsigned char)worst; ch = true; }\n"
"            }\n"
"            for (int id : order) for (int al = 0; al < NA; al++) {\n"
"                int best = vA[(size_t)id * NA + al];\n"
"                for (int sx : mv_succ[id]) { int v = vP[(size_t)sx * NA + al]; int need = v >= INF2 - 3 ? INF2 : v + 3; if (need > CMAX) need = INF2; if (need < best) best = need; }\n"
"                for (int sx : dr_succ[id]) { int v = vP[(size_t)sx * NA + al]; if (v < best) best = v; }\n"
"                if (best != vP[(size_t)id * NA + al]) { vP[(size_t)id * NA + al] = (unsigned char)best; ch = true; }\n"
"            }\n"
"            if (!ch) { printf(\"converged after %d iterations" + BS + "n\", iter); break; }\n"
"        }\n"
"        int okst = 0; printf(\"advice scheme %d (%d values): start values\", ADV, NA);\n"
"        for (int al = 0; al < NA; al++) { printf(\" %d\", (int)vA[(size_t)start * NA + al]); if (vA[(size_t)start * NA + al] < INF2) okst++; }\n"
"        printf(\"%c\", 10);\n"
"        printf(\"RESULT (advice %d): start safe for %d of %d advice values (%d units for each letter)%c\", ADV, okst, NA, CR, 10);\n"
"        return 0;\n"
"    }\n")
s = s[:a] + new + s[a:]
s = s.replace("[LAM=0] [BLOCKFREE=1] [LOOK=0]\n", "[LAM=0] [BLOCKFREE=1] [LOOK=0] [ADV=0]\n", 1)
open(W + "thin4.cpp", "w", encoding="utf-8").write(s)
print("patched thin4.cpp (advice)")
