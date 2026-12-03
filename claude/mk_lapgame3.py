"""Builds lapgame3.cpp from lapgame2.cpp: one game per ending word u (seams (u | sigma) instead of "every ending")."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "lapgame2.cpp", encoding="utf-8").read()
a = s.index("    // ---- condition (2): every legal ending of K letters")
b = s.index("    // ---- universal prefixes")
c = s.index("    return 0;\n}", b)
head = s[:a]
prefix_block = s[b:c]
new_mid = r'''
    // ---- pure safety first
    std::vector<char> P(N), S(N);
    auto gfp = [&](std::vector<unsigned char> &X0) {
        int iter = 0; bool changed = true;
        while (changed) {
            changed = false; iter++;
            std::vector<unsigned char> NX = X0;
            for (int letter = 0; letter < 6; letter++) {
                int h = letter / 3 + 1, g = letter % 3;
                if (!((LMASK >> letter) & 1)) continue;
                for (int gr2 = 0; gr2 < 3; gr2++) {
                    unsigned char src = 0; int gr = ((gr2 - g) % 3 + 3) % 3;
                    for (int lh = 1; lh <= 2; lh++) if (g <= lh && lh <= g + h) src |= (unsigned char)(1 << layer(lh, gr));
                    if (!src) continue;
                    unsigned char tb = (unsigned char)(1 << layer(h, gr2));
                    bool any = false;
                    for (size_t x = 0; x < N; x++) { S[x] = (X0[x] & tb) ? 1 : 0; any |= S[x]; }
                    if (any) pre_letter(letter, S, P); else std::fill(P.begin(), P.end(), 0);
                    for (size_t x = 0; x < N; x++) if (!P[x] && (NX[x] & src)) NX[x] &= (unsigned char)~src;
                }
            }
            for (size_t x = 0; x < N; x++) if (NX[x] != X0[x]) { changed = true; break; }
            X0.swap(NX);
        }
        size_t cnt = 0; for (size_t x = 0; x < N; x++) cnt += __builtin_popcount(X0[x]);
        return cnt;
    };
    std::vector<unsigned char> Xsafe(N, 63);
    { size_t cnt = gfp(Xsafe); printf("pure safety: winning states %zu\n", cnt); fflush(stdout); }
    FILE *fo = fopen(outfile, "w");
    long long total_seams = 0;
    // ---- one game per ending word u of length 1..K
    for (int KL = 1; KL <= K; KL++) {
        std::vector<int> word(KL, 0);
        while (true) {
            bool okw = true; for (int i = 0; i + 1 < KL && okw; i++) if (!tightL(word[i], word[i + 1])) okw = false;
            for (int i = 0; i < KL && okw; i++) if (!((LMASK >> word[i]) & 1)) okw = false;
            if (okw) {
                // R_u by backward steps
                std::vector<char> R = accs, R2(N);
                for (int i = KL - 1; i >= 0; i--) { pre_letter(word[i], R, R2); R.swap(R2); }
                int sg = 0; for (int i = 0; i < KL; i++) sg += word[i] % 3;
                std::vector<unsigned char> X = Xsafe; size_t ru = 0;
                for (size_t x = 0; x < N; x++) ru += R[x];
                for (int lh = 1; lh <= 2; lh++) {
                    int h = word[0] / 3 + 1, g = word[0] % 3; if (!(g <= lh && lh <= g + h)) continue;
                    int gr = (((BMOD - sg) % 3) + 3) % 3; unsigned char bit = (unsigned char)(1 << layer(lh, gr));
                    for (size_t x = 0; x < N; x++) if (!R[x]) X[x] &= (unsigned char)~bit;
                }
                size_t cnt = gfp(X);
                std::string us; for (int l : word) us.push_back((char)(48 + l));
                printf("ending %s: configurations that can finish %zu, winning states %zu", us.c_str(), ru, cnt); fflush(stdout);
                if (cnt > 0 && LU >= 1) {
                    // prefixes sigma with a run into X; seam = u sigma
                    std::vector<int> mark(N, 0); int stamp = 0;
                    struct Node { std::vector<int> w; std::vector<int> set; };
                    std::vector<Node> cur; { Node n; n.set.push_back(0); cur.push_back(n); }
                    std::vector<std::string> univ; long long found = 0;
                    auto has_univ_factor = [&](const std::string &w) { for (auto &u2 : univ) if (u2.size() <= w.size() && w.compare(0, u2.size(), u2) == 0) return true; return false; };
                    for (int len = 1; len <= LU; len++) {
                        std::vector<Node> nxt;
                        for (auto &nd : cur) {
                            stamp++; std::vector<int> cl = nd.set; for (int x : cl) mark[x] = stamp;
                            for (size_t i = 0; i < cl.size(); i++) { int x = cl[i]; for (int e = fhead[x]; e < fhead[x + 1]; e++) { int y = fedge[e]; if (mark[y] != stamp) { mark[y] = stamp; cl.push_back(y); } } }
                            for (int letter = 0; letter < 6; letter++) {
                                if (!((LMASK >> letter) & 1)) continue;
                                if (!nd.w.empty() && !tightL(nd.w.back(), letter)) continue;
                                if (nd.w.empty() && !tightL(word[KL - 1], letter)) continue;
                                std::string ws; for (int l : nd.w) ws.push_back((char)(48 + l)); ws.push_back((char)(48 + letter));
                                if (has_univ_factor(ws)) continue;
                                Node n2; n2.w = nd.w; n2.w.push_back(letter);
                                stamp++;
                                for (int x : cl) { const int *a = &addt[((size_t)x * 6 + letter) * NJ]; for (int j = 0; j < NJ; j++) if (a[j] >= 0 && mark[a[j]] != stamp) { mark[a[j]] = stamp; n2.set.push_back(a[j]); } }
                                if (n2.set.empty()) continue;
                                int sg2 = 0; for (int l : n2.w) sg2 += l % 3;
                                unsigned char bit = (unsigned char)(1 << layer(letter / 3 + 1, sg2 % 3));
                                bool win = false; for (int x : n2.set) if (X[x] & bit) { win = true; break; }
                                if (win) { found++; univ.push_back(ws); if (fo) fprintf(fo, "%s%s %d\n", us.c_str(), ws.c_str(), KL); }
                                else nxt.push_back(std::move(n2));
                            }
                        }
                        cur.swap(nxt);
                        if (cur.empty()) break;
                    }
                    printf(", seams (u | sigma) with |sigma| <= %d: %lld", LU, found); total_seams += found;
                }
                printf("\n"); fflush(stdout);
            }
            int i = KL - 1; while (i >= 0 && word[i] == 5) { word[i] = 0; i--; }
            if (i < 0) break;
            word[i]++;
        }
    }
    if (fo) fclose(fo);
    printf("seams written: %lld\n", total_seams);
'''
out = head + new_mid + "    return 0;\n}\n"
out = out.replace("usage: lapgame2", "usage: lapgame3").replace("K = -1: no condition (2).", "K: longest ending word tried (one game per ending).")
open(W + "lapgame3.cpp", "w", encoding="utf-8").write(out)
print("written lapgame3.cpp")
