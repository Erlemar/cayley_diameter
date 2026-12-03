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
// usage: lapgame2 BMOD KMOV LEFT LMAX OMAX MCAP RSTR SMAX CMAX CINIT K LU outfile [maxcfg=14000000] [LMASK=63]
//                [DUMP=1] [OMIN=-8] [verbose=0]
//   K = -1: no condition (2).   LU: longest prefix tried (0: none).
#include "lapn_core.h"
#include <cstdint>
typedef uint64_t u64;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
int main(int argc, char **argv) {
    if (argc < 14) { fprintf(stderr, "usage: lapgame2 BMOD KMOV LEFT LMAX OMAX MCAP RSTR SMAX CMAX CINIT K LU outfile [maxcfg] [LMASK] [DUMP] [OMIN] [verbose]\n"); return 1; }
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
    // ---- condition (2): every legal ending of K letters
    if (K >= 0) {
        std::vector<std::vector<char> > stack(K + 1, std::vector<char>(N));
        stack[0] = accs;
        std::vector<int> word(K > 0 ? K : 1, 0); long long nwords = 0, nodes = 0;
        // depth d: stack[d] = R for the suffix word[K-d .. K-1]; the next letter is put in front
        struct Fr { int d; int next; };
        std::vector<Fr> frames; frames.push_back({0, 0});
        while (!frames.empty()) {
            int d = frames.back().d;
            if (d == K) {
                int sg = 0; for (int i = 0; i < K; i++) sg += word[i] % 3;
                nwords++;
                for (int lh = 1; lh <= 2; lh++) {
                    if (K > 0) { int h = word[0] / 3 + 1, g = word[0] % 3; if (!(g <= lh && lh <= g + h)) continue; }
                    int gr = (((BMOD - sg) % 3) + 3) % 3; unsigned char bit = (unsigned char)(1 << layer(lh, gr));
                    const std::vector<char> &R = stack[K];
                    for (size_t x = 0; x < N; x++) if (!R[x]) X[x] &= (unsigned char)~bit;
                }
                frames.pop_back(); continue;
            }
            if (frames.back().next > 5) { frames.pop_back(); continue; }
            int letter = frames.back().next++;
            if (!((LMASK >> letter) & 1)) continue;
            // the letter goes to position K - d - 1; it must be tight with the letter after it
            if (d > 0 && !tightL(letter, word[K - d])) continue;
            word[K - d - 1] = letter;
            pre_letter(letter, stack[d], stack[d + 1]); nodes++;
            frames.push_back({d + 1, 0});
        }
        size_t cnt = 0; for (size_t x = 0; x < N; x++) cnt += __builtin_popcount(X[x]);
        printf("endings of %d letters: %lld words, %lld steps; states that pass condition (2): %zu of %zu\n", K, nwords, nodes, cnt, 6 * N); fflush(stdout);
    }
    // ---- greatest fixed point
    std::vector<char> P(N), S(N);
    int iter = 0; bool changed = true;
    while (changed) {
        changed = false; iter++;
        std::vector<unsigned char> NX = X;
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3;
            if (!((LMASK >> letter) & 1)) continue;
            for (int gr2 = 0; gr2 < 3; gr2++) {
                unsigned char src = 0; int gr = ((gr2 - g) % 3 + 3) % 3;
                for (int lh = 1; lh <= 2; lh++) if (g <= lh && lh <= g + h) src |= (unsigned char)(1 << layer(lh, gr));
                if (!src) continue;
                unsigned char tb = (unsigned char)(1 << layer(h, gr2));
                for (size_t x = 0; x < N; x++) S[x] = (X[x] & tb) ? 1 : 0;
                pre_letter(letter, S, P);
                for (size_t x = 0; x < N; x++) if (!P[x] && (NX[x] & src)) NX[x] &= (unsigned char)~src;
            }
        }
        size_t cnt = 0, rem = 0;
        for (size_t x = 0; x < N; x++) { if (NX[x] != X[x]) { changed = true; rem += __builtin_popcount(X[x] ^ NX[x]); } cnt += __builtin_popcount(NX[x]); }
        X.swap(NX);
        if (verbose || !changed) printf("iteration %d: removed %zu, winning states %zu\n", iter, rem, cnt);
        fflush(stdout);
    }
    for (int lh = 1; lh <= 2; lh++) for (int gr = 0; gr < 3; gr++) { size_t c1 = 0; for (size_t x = 0; x < N; x++) c1 += (X[x] >> layer(lh, gr)) & 1; printf("  after h=%d, sum of g = %d mod 3: winning configurations %zu\n", lh, gr, c1); }
    fflush(stdout);
    // ---- universal prefixes
    if (LU >= 1) {
        FILE *fo = fopen(outfile, "w");
        std::vector<int> mark(N, 0); int stamp = 0;
        struct Node { std::vector<int> w; std::vector<int> set; };
        std::vector<Node> cur; { Node n; n.set.push_back(0); cur.push_back(n); }
        std::vector<std::string> univ; long long tried = 0, found = 0; size_t maxset = 0;
        auto has_univ_factor = [&](const std::string &w) { for (auto &u : univ) if (u.size() <= w.size() && w.find(u) != std::string::npos) return true; return false; };
        for (int len = 1; len <= LU; len++) {
            std::vector<Node> nxt; long long f0 = found;
            for (auto &nd : cur) {
                // closure of the set under internal moves
                stamp++; std::vector<int> cl = nd.set; for (int x : cl) mark[x] = stamp;
                for (size_t i = 0; i < cl.size(); i++) { int x = cl[i]; for (int e = fhead[x]; e < fhead[x + 1]; e++) { int y = fedge[e]; if (mark[y] != stamp) { mark[y] = stamp; cl.push_back(y); } } }
                for (int letter = 0; letter < 6; letter++) {
                    if (!((LMASK >> letter) & 1)) continue;
                    if (!nd.w.empty() && !tightL(nd.w.back(), letter)) continue;
                    std::string ws; for (int l : nd.w) ws.push_back((char)(48 + l)); ws.push_back((char)(48 + letter));
                    if (has_univ_factor(ws)) continue;
                    Node n2; n2.w = nd.w; n2.w.push_back(letter);
                    stamp++;
                    for (int x : cl) { const int *a = &addt[((size_t)x * 6 + letter) * NJ]; for (int j = 0; j < NJ; j++) if (a[j] >= 0 && mark[a[j]] != stamp) { mark[a[j]] = stamp; n2.set.push_back(a[j]); } }
                    if (n2.set.empty()) continue;
                    tried++; if (n2.set.size() > maxset) maxset = n2.set.size();
                    int sg = 0; for (int l : n2.w) sg += l % 3;
                    unsigned char bit = (unsigned char)(1 << layer(letter / 3 + 1, sg % 3));
                    bool win = false; for (int x : n2.set) if (X[x] & bit) { win = true; break; }
                    if (win) { found++; univ.push_back(ws); if (fo) fprintf(fo, "%s 0\n", ws.c_str()); }
                    else nxt.push_back(std::move(n2));
                }
            }
            printf("prefixes of length %d: universal %lld (new), still open %zu, largest set %zu\n", len, found - f0, nxt.size(), maxset); fflush(stdout);
            cur.swap(nxt);
            if (cur.empty()) break;
        }
        if (fo) fclose(fo);
        printf("universal prefixes written: %lld (words tried %lld)\n", found, tried);
    }
    return 0;
}
