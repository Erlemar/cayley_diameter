// Safety game with lookahead on an explicit ring alphabet (compressed exact-code lap, lapn_core.h).
//
// LETTERS: list of letters "hg,hg,..." (h = skip, g = zeros on the right of the right-mover), for example
// "11,21,31".  The adversary keeps the lift free of same-type crossings (h_prev <= g + h) and, with TIGHT = 1,
// every left-mover skipped (g <= h_prev).  We see the next K >= 1 letters.  A state is (configuration, the K
// letters); X is the largest set of states from which, for every letter that may follow, there is an answer to
// the first of the K letters that lands in X.
//
// usage: lapgame7 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT K LETTERS TIGHT [maxcfg=30000000] [verbose=0] [threads=4]
#include "lapn_core.h"
#include <cstdint>
#include <thread>
#include <atomic>
typedef uint64_t u64;
int main(int argc, char **argv) {
    if (argc < 13) { fprintf(stderr, "usage: lapgame7 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT K LETTERS TIGHT [maxcfg] [verbose] [threads]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); MCAP = atoi(argv[5]);
    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]); int K = atoi(argv[10]); std::string LT = argv[11]; int TIGHT = atoi(argv[12]);
    size_t maxcfg = argc > 13 ? (size_t)atoll(argv[13]) : 30000000; int verbose = argc > 14 ? atoi(argv[14]) : 0; int NT = argc > 15 ? atoi(argv[15]) : 4;
    std::string PW = argc > 16 ? argv[16] : "";      // periodic words: letter indices as digits, words separated by commas
    BUDG = 1; DUMPOK = 1;
    if (K < 1) { fprintf(stderr, "K >= 1 (use lapgame6 for K = 0)\n"); return 1; }
    std::vector<int> LH, LG;
    for (size_t i = 0; i + 1 < LT.size(); i += 3) { LH.push_back(LT[i] - 48); LG.push_back(LT[i + 1] - 48); }
    int NLET = (int)LH.size();
    auto legal = [&](int a, int b) { int lh = LH[a], h = LH[b], g = LG[b]; if (lh > g + h) return false; if (TIGHT && g > lh) return false; return true; };
    std::unordered_map<std::string, int> id; std::vector<Cfg> cfgs;
    std::vector<int> jfrom, jto; std::vector<int> addt; int NJ = MCAP + 1;
    auto get = [&](const Cfg &c) { auto it = id.find(c); if (it != id.end()) return it->second; int k = (int)cfgs.size(); id.emplace(c, k); cfgs.push_back(c); return k; };
    { Cfg c; c.push_back((char)mklast(0, 0, 0, CINIT)); get(c); }
    for (size_t x = 0; x < cfgs.size(); x++) {
        if (cfgs.size() > maxcfg) { printf("more than %zu configurations: stopped\n", maxcfg); return 2; }
        Cfg cx = cfgs[x]; std::vector<Cfg> out; moves(cx, out);
        for (auto &d : out) { int y = get(d); jfrom.push_back((int)x); jto.push_back(y); }
        if (addt.size() < (x + 1) * NLET * NJ) addt.resize((x + 1) * NLET * NJ, -1);
        for (int letter = 0; letter < NLET; letter++)
            for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_letter(cx, LH[letter], LG[letter], j, dd)) { int y = get(dd); addt[(x * NLET + letter) * NJ + j] = y; } }
    }
    size_t N = cfgs.size(); addt.resize(N * NLET * NJ, -1);
    { std::unordered_map<std::string, int> empty; id.swap(empty); std::vector<Cfg> e2; cfgs.swap(e2); }
    size_t E = jfrom.size();
    std::vector<int> rhead(N + 1, 0), redge(E);
    for (size_t e = 0; e < E; e++) rhead[jto[e] + 1]++;
    for (size_t x = 0; x < N; x++) rhead[x + 1] += rhead[x];
    { std::vector<int> fp(rhead.begin(), rhead.end() - 1); for (size_t e = 0; e < E; e++) redge[fp[jto[e]]++] = jfrom[e]; }
    { std::vector<int> e1, e2; jfrom.swap(e1); jto.swap(e2); }
    if (!PW.empty()) {
        std::vector<char> P(N); std::vector<int> stq; stq.reserve(N); size_t st = 0; int bad = 0, tot = 0;
        while (st < PW.size()) {
            size_t en = PW.find(',', st); if (en == std::string::npos) en = PW.size();
            std::string ws = PW.substr(st, en - st); st = en + 1; int L = (int)ws.size(); if (!L) continue;
            std::vector<std::vector<char> > A(L, std::vector<char>(N, 1)); bool changed = true;
            while (changed) { changed = false;
                for (int i = L - 1; i >= 0; i--) { int letter = ws[i] - 48; const std::vector<char> &T = A[(i + 1) % L]; stq.clear();
                    for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * NLET + letter) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && T[a[j]]) ok = 1; P[x] = ok; if (ok) stq.push_back((int)x); }
                    while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!P[y]) { P[y] = 1; stq.push_back(y); } } }
                    for (size_t x = 0; x < N; x++) if (A[i][x] && !P[x]) { A[i][x] = 0; changed = true; } } }
            size_t cnt = 0; for (size_t x = 0; x < N; x++) cnt += A[0][x]; tot++;
            if (!cnt) { bad++; printf("periodic word without a run:"); for (char ch : ws) printf(" %d;%d", LH[ch - 48], LG[ch - 48]); printf("%c", 10); fflush(stdout); }
        }
        printf("periodic words %d, without a run %d" "%c", tot, bad, 10);
        return 0;
    }
    // words
    std::vector<std::vector<int> > words; std::unordered_map<u64, int> wid;
    { std::vector<int> w(K, 0), pos(K, 0); int k = 0; pos[0] = -1;
      while (k >= 0) { pos[k]++; if (pos[k] >= NLET) { k--; continue; } int l = pos[k]; if (k > 0 && !legal(w[k - 1], l)) continue; w[k] = l;
          if (k < K - 1) { k++; pos[k] = -1; continue; }
          u64 c = 0; for (int i = 0; i < K; i++) c = c * 16 + w[i]; wid[c] = (int)words.size(); words.push_back(w); } }
    size_t NW = words.size();
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d K=%d letters %s%s: configurations %zu, internal moves %zu, lookahead words %zu\n",
           BMOD, KMOV, LEFT, LMAX, MCAP, RSTR, SMAX, CMAX, CINIT, K, LT.c_str(), TIGHT ? " tight" : "", N, E, NW); fflush(stdout);
    std::vector<char> X(NW * N, 1);
    int iter = 0; bool changed = true;
    while (changed) {
        changed = false; iter++;
        std::vector<char> NX = X;
        std::atomic<size_t> next(0);
        auto work = [&]() {
            std::vector<char> P(N); std::vector<int> stq; stq.reserve(N);
            while (true) {
                size_t wi = next.fetch_add(1); if (wi >= NW) break;
                const std::vector<int> &w = words[wi]; int first = w[0];
                char *NXW = &NX[wi * N];
                for (int l = 0; l < NLET; l++) {
                    if (!legal(w[K - 1], l)) continue;
                    u64 c = 0; for (int i = 1; i < K; i++) c = c * 16 + w[i]; c = c * 16 + l; auto it = wid.find(c); if (it == wid.end()) continue;
                    const char *XT = &X[(size_t)it->second * N];
                    stq.clear();
                    for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * NLET + first) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && XT[a[j]]) ok = 1; P[x] = ok; if (ok) stq.push_back((int)x); }
                    while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!P[y]) { P[y] = 1; stq.push_back(y); } } }
                    for (size_t x = 0; x < N; x++) if (!P[x]) NXW[x] = 0;
                }
            }
        };
        std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(work); for (auto &t : th) t.join();
        size_t cnt = 0, rem = 0;
        for (size_t i = 0; i < NW * N; i++) { if (NX[i] != X[i]) { changed = true; rem++; } cnt += NX[i]; }
        X.swap(NX);
        if (verbose || !changed) printf("iteration %d: removed %zu, winning states %zu\n", iter, rem, cnt);
        fflush(stdout);
        if (!cnt) break;
    }
    size_t tot = 0; for (size_t i = 0; i < NW * N; i++) tot += X[i];
    printf("winning states %zu (of %zu)\n", tot, NW * N);
    return 0;
}
