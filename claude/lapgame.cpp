// Safety game on the configurations of the exact-code lap (same model as lapcdfa.cpp with BUDG = 1).
//
// The ring is read letter by letter from an origin.  Before every letter we may do any number of internal moves
// (jumps, stores, drops), then the letter is added.  The adversary chooses the letters, subject to
//   tightness            g <= h_prev <= g + h
//   ballot condition     energy = sum of (g - 1) over the letters read so far is never negative
// The energy is kept exactly up to EMAX; the level EMAX stands for "EMAX or more" (it never goes down).
// A game state is (configuration, h_prev, energy level, sum of g modulo 3).  The winning region is the largest
// set X of states such that from every state of X
//   every legal letter has an answer (internal moves, then ADD with some j) that lands in X again, and
//   (FIN = 1) if the sum of g is BMOD modulo 3, the configuration can be completed by internal moves alone
//   (every code divisible by 3 and a packet), so the ring may end there.
// If the start state (empty list, energy 0) is in X, then every tight ring with b = BMOD modulo 3 and b >= a is
// sorted with waste at most e + CINIT: choose the origin by the cycle lemma and follow the strategy.
//
// usage: lapgame BMOD KMOV LEFT LMAX OMAX MCAP RSTR SMAX CMAX CINIT EMAX FIN [maxcfg=6000000] [verbose=0] [LMASK=63] [STICKY=1] [GMIN_TOP=0] [DUMP=1] [OMIN=-8]
#include "lapg_core.h"
#include <cstdint>
typedef uint64_t u64;
int main(int argc, char **argv) {
    if (argc < 13) { fprintf(stderr, "usage: lapgame BMOD KMOV LEFT LMAX OMAX MCAP RSTR SMAX CMAX CINIT EMAX FIN [maxcfg] [verbose]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); OMAX = atoi(argv[5]); MCAP = atoi(argv[6]);
    RSTR = atoi(argv[7]); SMAX = atoi(argv[8]); CMAX = atoi(argv[9]); int CINIT = atoi(argv[10]); int EMAX = atoi(argv[11]); int FIN = atoi(argv[12]);
    size_t maxcfg = argc > 13 ? (size_t)atoll(argv[13]) : 6000000; int verbose = argc > 14 ? atoi(argv[14]) : 0;
    int LMASK = argc > 15 ? atoi(argv[15]) : 63;       // allowed letters of the adversary (bit = letter index)
    int STICKY = argc > 16 ? atoi(argv[16]) : 1;       // 1: the top energy level never goes down (sound); 0: it does (diagnostic)
    int GMIN_TOP = argc > 17 ? atoi(argv[17]) : 0;     // diagnostic: at the top level only letters with g >= this
    DUMPOK = argc > 18 ? atoi(argv[18]) : 1;
    OMIN = argc > 19 ? atoi(argv[19]) : -8;
    BUDG = 1;
    if ((EMAX + 1) * 6 > 64) { fprintf(stderr, "EMAX too large\n"); return 1; }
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
    // reverse internal graph
    std::vector<int> rhead(N + 1, 0), redge(jfrom.size());
    for (size_t e = 0; e < jto.size(); e++) rhead[jto[e] + 1]++;
    for (size_t x = 0; x < N; x++) rhead[x + 1] += rhead[x];
    { std::vector<int> fp(rhead.begin(), rhead.end() - 1); for (size_t e = 0; e < jto.size(); e++) redge[fp[jto[e]]++] = jfrom[e]; }
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d OMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d EMAX=%d FIN=%d: configurations %zu, internal moves %zu\n",
           BMOD, KMOV, LEFT, LMAX, OMAX, MCAP, RSTR, SMAX, CMAX, CINIT, EMAX, FIN, N, jfrom.size()); fflush(stdout);
    std::vector<int> stq; stq.reserve(N);
    auto pre_star = [&](std::vector<char> &P) {      // P: start set (0/1); closes it under "can reach by internal moves"
        stq.clear(); for (size_t x = 0; x < N; x++) if (P[x]) stq.push_back((int)x);
        while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!P[y]) { P[y] = 1; stq.push_back(y); } } }
    };
    std::vector<char> accs(N, 0); for (size_t x = 0; x < N; x++) accs[x] = accepting(cfgs[x]) ? 1 : 0;
    pre_star(accs);
    { size_t na = 0; for (size_t x = 0; x < N; x++) na += accs[x]; printf("configurations that can be completed by internal moves: %zu\n", na); }
    // layers: (lasth - 1, energy, gres)
    int NE = EMAX + 1; int NL = 2 * NE * 3;
    auto layer = [&](int lh, int en, int gr) { return ((lh - 1) * NE + en) * 3 + gr; };
    std::vector<u64> X(N, NL == 64 ? ~0ULL : ((1ULL << NL) - 1));
    if (FIN) for (int lh = 1; lh <= 2; lh++) for (int en = 0; en < NE; en++) { u64 bit = 1ULL << layer(lh, en, BMOD); for (size_t x = 0; x < N; x++) if (!accs[x]) X[x] &= ~bit; }
    std::vector<char> P(N);
    int iter = 0; bool changed = true;
    while (changed) {
        changed = false; iter++;
        std::vector<u64> NX = X;
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3;
            if (!((LMASK >> letter) & 1)) continue;
            for (int en2 = 0; en2 < NE; en2++) for (int gr2 = 0; gr2 < 3; gr2++) {
                // source layers that lead to (h, en2, gr2) with this letter
                u64 src = 0;
                for (int lh = 1; lh <= 2; lh++) { if (!(g <= lh && lh <= g + h)) continue;
                    for (int en = 0; en < NE; en++) { int e2 = en + g - 1; if (e2 < 0) continue; if (en == EMAX && g < GMIN_TOP) continue; if (en == EMAX && STICKY) e2 = EMAX; if (e2 > EMAX) e2 = EMAX; if (e2 != en2) continue;
                        int gr = ((gr2 - g) % 3 + 3) % 3; src |= 1ULL << layer(lh, en, gr); } }
                if (!src) continue;
                u64 tb = 1ULL << layer(h, en2, gr2);
                for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * 6 + letter) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && (X[a[j]] & tb)) ok = 1; P[x] = ok; }
                pre_star(P);
                for (size_t x = 0; x < N; x++) if (!P[x] && (NX[x] & src)) { NX[x] &= ~src; }
            }
        }
        size_t cnt = 0, rem = 0;
        for (size_t x = 0; x < N; x++) { if (NX[x] != X[x]) { changed = true; rem += __builtin_popcountll(X[x] ^ NX[x]); } cnt += __builtin_popcountll(NX[x]); }
        X.swap(NX);
        printf("iteration %d: removed %zu, winning states %zu\n", iter, rem, cnt); fflush(stdout);
    }
    // per energy level
    for (int en = 0; en < NE; en++) { size_t c1 = 0, c2 = 0; for (size_t x = 0; x < N; x++) for (int gr = 0; gr < 3; gr++) { c1 += (X[x] >> layer(1, en, gr)) & 1; c2 += (X[x] >> layer(2, en, gr)) & 1; }
        printf("  energy %d%s: winning states after h=1: %zu, after h=2: %zu (of %zu each)\n", en, en == EMAX ? "+" : "", c1, c2, 3 * N); }
    // the start: empty list, energy 0, sum of g = 0, any first letter with g >= 1
    bool startok = true;
    for (int letter = 0; letter < 6; letter++) { int h = letter / 3 + 1, g = letter % 3; if (g < 1) continue;
        int e2 = std::min(EMAX, g - 1); u64 tb = 1ULL << layer(h, e2, g % 3);
        bool ok = false;
        // the start configuration has no internal moves: only the ADD
        const int *a = &addt[(0 * 6 + letter) * NJ]; for (int j = 0; j < NJ; j++) if (a[j] >= 0 && (X[a[j]] & tb)) ok = true;
        printf("  first letter (%d;%d): %s\n", h, g, ok ? "won" : "LOST"); if (!ok) startok = false; }
    printf("start state: %s\n", startok ? "WINNING" : "not winning");
    return 0;
}
