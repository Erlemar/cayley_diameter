// Safety game on the compressed exact-code lap for a larger ring alphabet (lapn_core.h).
//
// Letters (h; g): a right-mover that skips h left-movers (code b - h, credit +h), with g zeros on its right.
//   h in 1 .. HN  (with HN = 3 a right-mover may need nothing: h = 3),  g in 0 .. GN - 1.
// The adversary must keep the lift free of same-type crossings:  h_prev <= g + h.
// TIGHT = 1: also g <= h_prev (every left-mover is skipped by somebody); TIGHT = 0: free left-movers allowed.
// X = largest set of states (configuration, h_prev) such that every legal letter has an answer in X.
//
// usage: lapgame6 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT HN GN TIGHT [maxcfg=30000000] [verbose=0]
#include "lapn_core.h"
#include <cstdint>
typedef uint64_t u64;
int main(int argc, char **argv) {
    if (argc < 13) { fprintf(stderr, "usage: lapgame6 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT HN GN TIGHT [maxcfg] [verbose]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); MCAP = atoi(argv[5]);
    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]); int HN = atoi(argv[10]); int GN = atoi(argv[11]); int TIGHT = atoi(argv[12]);
    size_t maxcfg = argc > 13 ? (size_t)atoll(argv[13]) : 30000000; int verbose = argc > 14 ? atoi(argv[14]) : 0;
    BUDG = 1; DUMPOK = 1;
    int NLET = HN * GN;
    auto legal = [&](int lh, int h, int g) { if (lh > g + h) return false; if (TIGHT && g > lh) return false; return true; };
    std::unordered_map<std::string, int> id; std::vector<Cfg> cfgs;
    std::vector<int> jfrom, jto; std::vector<int> addt; int NJ = MCAP + 1;
    auto get = [&](const Cfg &c) { auto it = id.find(c); if (it != id.end()) return it->second; int k = (int)cfgs.size(); id.emplace(c, k); cfgs.push_back(c); return k; };
    { Cfg c; c.push_back((char)mklast(0, 0, 0, CINIT)); get(c); }
    for (size_t x = 0; x < cfgs.size(); x++) {
        if (cfgs.size() > maxcfg) { printf("more than %zu configurations: stopped\n", maxcfg); return 2; }
        Cfg cx = cfgs[x]; std::vector<Cfg> out; moves(cx, out);
        for (auto &d : out) { int y = get(d); jfrom.push_back((int)x); jto.push_back(y); }
        if (addt.size() < (x + 1) * NLET * NJ) addt.resize((x + 1) * NLET * NJ, -1);
        for (int letter = 0; letter < NLET; letter++) { int h = letter / GN + 1, g = letter % GN;
            for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_letter(cx, h, g, j, dd)) { int y = get(dd); addt[(x * NLET + letter) * NJ + j] = y; } } }
    }
    size_t N = cfgs.size(); addt.resize(N * NLET * NJ, -1);
    { std::unordered_map<std::string, int> empty; id.swap(empty); std::vector<Cfg> e2; cfgs.swap(e2); }
    size_t E = jfrom.size();
    std::vector<int> rhead(N + 1, 0), redge(E);
    for (size_t e = 0; e < E; e++) rhead[jto[e] + 1]++;
    for (size_t x = 0; x < N; x++) rhead[x + 1] += rhead[x];
    { std::vector<int> fp(rhead.begin(), rhead.end() - 1); for (size_t e = 0; e < E; e++) redge[fp[jto[e]]++] = jfrom[e]; }
    { std::vector<int> e1, e2; jfrom.swap(e1); jto.swap(e2); }
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d h up to %d, g up to %d, %s: configurations %zu, internal moves %zu\n",
           BMOD, KMOV, LEFT, LMAX, MCAP, RSTR, SMAX, CMAX, CINIT, HN, GN - 1, TIGHT ? "every left-mover skipped" : "free left-movers allowed", N, E); fflush(stdout);
    std::vector<int> stq; stq.reserve(N);
    std::vector<unsigned char> X(N, (unsigned char)((1 << HN) - 1)), NX;
    std::vector<char> P(N);
    int iter = 0; bool changed = true;
    while (changed) {
        changed = false; iter++; NX = X;
        for (int letter = 0; letter < NLET; letter++) {
            int h = letter / GN + 1, g = letter % GN; unsigned char src = 0;
            for (int lh = 1; lh <= HN; lh++) if (legal(lh, h, g)) src |= (unsigned char)(1 << (lh - 1));
            if (!src) continue;
            unsigned char tb = (unsigned char)(1 << (h - 1));
            stq.clear();
            for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * NLET + letter) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && (X[a[j]] & tb)) ok = 1; P[x] = ok; if (ok) stq.push_back((int)x); }
            while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!P[y]) { P[y] = 1; stq.push_back(y); } } }
            for (size_t x = 0; x < N; x++) if (!P[x] && (NX[x] & src)) NX[x] &= (unsigned char)~src;
        }
        size_t cnt = 0, rem = 0;
        for (size_t x = 0; x < N; x++) { if (NX[x] != X[x]) { changed = true; rem += __builtin_popcount(X[x] ^ NX[x]); } cnt += __builtin_popcount(NX[x]); }
        X.swap(NX);
        if (verbose || !changed) printf("iteration %d: removed %zu, winning states %zu\n", iter, rem, cnt);
        fflush(stdout);
        if (!cnt) break;
    }
    for (int lh = 1; lh <= HN; lh++) { size_t c1 = 0; for (size_t x = 0; x < N; x++) c1 += (X[x] >> (lh - 1)) & 1; printf("  after h=%d: safe configurations %zu\n", lh, c1); }
    return 0;
}
