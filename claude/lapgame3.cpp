// Safety game on the configurations of the exact-code lap (same model as lapcdfa.cpp with BUDG = 1, plus DUMP).
//
// The ring is read letter by letter from an origin.  Before every letter we may do any number of internal moves
// (jumps, stores, dumps, drops), then the letter is added.  The adversary chooses the letters, subject only to
// tightness (g <= h_prev <= g + h).  We know the whole ring, but the strategy computed here uses only
//   the current configuration, the next letter, and the last K letters of the ring once they are all that is left.
// A game state is (configuration, h_prev, sum of g modulo 3).  X is the largest set of states such that from
// every state of X
//   (1) every legal letter has an answer (internal moves, then ADD with some j) that lands in X again, and
//   (2) for every legal word u of K letters that brings the sum of g to BMOD modulo 3 there is a run over u that
//       ends with every code divisible by 3 and a packet (so the ring may end with u).
// A word sigma is a universal prefix if some run over sigma from the empty list ends in X.  A tight ring with
// b = BMOD modulo 3 that contains a universal prefix (and has at least |sigma| + K letters) is sorted with waste
// at most e + CINIT: start the lap at sigma.
//
// usage: lapgame3 BMOD KMOV LEFT LMAX OMAX MCAP RSTR SMAX CMAX CINIT K LU outfile [maxcfg=14000000] [LMASK=63]
//                [DUMP=1] [OMIN=-8] [verbose=0]
//   K: longest ending word tried (one game per ending).   LU: longest prefix tried (0: none).
#include "lapg_core.h"
#include <cstdint>
typedef uint64_t u64;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
int main(int argc, char **argv) {
    if (argc < 14) { fprintf(stderr, "usage: lapgame3 BMOD KMOV LEFT LMAX OMAX MCAP RSTR SMAX CMAX CINIT K LU outfile [maxcfg] [LMASK] [DUMP] [OMIN] [verbose]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); OMAX = atoi(argv[5]); MCAP = atoi(argv[6]);
    RSTR = atoi(argv[7]); SMAX = atoi(argv[8]); CMAX = atoi(argv[9]); int CINIT = atoi(argv[10]); int K = atoi(argv[11]); int LU = atoi(argv[12]);
    const char *outfile = argv[13];
    size_t maxcfg = argc > 14 ? (size_t)atoll(argv[14]) : 14000000;
    int LMASK = argc > 15 ? atoi(argv[15]) : 63;
    DUMPOK = argc > 16 ? atoi(argv[16]) : 1;
    OMIN = argc > 17 ? atoi(argv[17]) : -8;
    int verbose = argc > 18 ? atoi(argv[18]) : 0;
    BUDG = 1;
    // ---- all configurations reachable from the empty list
    std::unordered_map<std::string, int> id; std::vector<Cfg> cfgs;
    std::vector<int> jfrom, jto;                 // internal moves
    std::vector<int> addt;                       // per configuration: 6 letters x (MCAP + 1) values of j
    int NJ = MCAP + 1;
    auto get = [&](const Cfg &c) { auto it = id.find(c); if (it != id.end()) return it->second; int k = (int)cfgs.size(); id.emplace(c, k); cfgs.push_back(c); return k; };
    { Cfg c; c.push_back((char)mklast(0, 0, 0, CINIT)); get(c); }
    for (size_t x = 0; x < cfgs.size(); x++) {
        if (cfgs.size() > maxcfg) { printf("more than %zu configurations: stopped\n", maxcfg); return 2; }
        Cfg cx = cfgs[x]; std::vector<Cfg> out; moves(cx, out);
        for (auto &d : out) { int y = get(d); jfrom.push_back((int)x); jto.push_back(y); }
        if (addt.size() < (x + 1) * 6 * NJ) addt.resize((x + 1) * 6 * NJ, -1);
        for (int letter = 0; letter < 6; letter++) { int h = letter / 3 + 1, g = letter % 3;
            for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_letter(cx, h, g, j, dd)) { int y = get(dd); addt[(x * 6 + letter) * NJ + j] = y; } } }
        if (verbose && (x & 0xFFFFF) == 0xFFFFF) fprintf(stderr, "  expanded %zu of %zu\n", x, cfgs.size());
    }
    size_t N = cfgs.size(); addt.resize(N * 6 * NJ, -1);
    { std::unordered_map<std::string, int> empty; id.swap(empty); }
    // forward and reverse internal graph
    size_t E = jfrom.size();
    std::vector<int> rhead(N + 1, 0), redge(E), fhead(N + 1, 0), fedge(E);
    for (size_t e = 0; e < E; e++) { rhead[jto[e] + 1]++; fhead[jfrom[e] + 1]++; }
    for (size_t x = 0; x < N; x++) { rhead[x + 1] += rhead[x]; fhead[x + 1] += fhead[x]; }
    { std::vector<int> fp(rhead.begin(), rhead.end() - 1), fq(fhead.begin(), fhead.end() - 1);
      for (size_t e = 0; e < E; e++) { redge[fp[jto[e]]++] = jfrom[e]; fedge[fq[jfrom[e]]++] = jto[e]; } }
    { std::vector<int> e1, e2; jfrom.swap(e1); jto.swap(e2); }
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d OMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d K=%d DUMP=%d: configurations %zu, internal moves %zu\n",
           BMOD, KMOV, LEFT, LMAX, OMAX, MCAP, RSTR, SMAX, CMAX, CINIT, K, DUMPOK, N, E); fflush(stdout);
    std::vector<int> stq; stq.reserve(N);
    auto pre_star = [&](std::vector<char> &P) {      // closes a set under "can reach it by internal moves"
        stq.clear(); for (size_t x = 0; x < N; x++) if (P[x]) stq.push_back((int)x);
        while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!P[y]) { P[y] = 1; stq.push_back(y); } } }
    };
    // Pre_letter(S): configurations from which internal moves followed by ADD(letter) can land in S
    auto pre_letter = [&](int letter, const std::vector<char> &S, std::vector<char> &P) {
        for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * 6 + letter) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && S[a[j]]) ok = 1; P[x] = ok; }
        pre_star(P);
    };
    std::vector<char> accs(N, 0); for (size_t x = 0; x < N; x++) accs[x] = accepting(cfgs[x]) ? 1 : 0;
    pre_star(accs);
    { size_t na = 0; for (size_t x = 0; x < N; x++) na += accs[x]; printf("configurations that can be completed by internal moves: %zu\n", na); fflush(stdout); }
    // layers: (lasth - 1) * 3 + gres
    auto layer = [&](int lh, int gr) { return (lh - 1) * 3 + gr; };
    std::vector<unsigned char> X(N, 63);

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
    return 0;
}
