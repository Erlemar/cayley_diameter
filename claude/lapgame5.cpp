// Safety game with lookahead on the compressed exact-code lap (lapn_core.h).
//
// As lapgame2, but before answering a letter we see the next K letters as well.  A game state is
//   (configuration, the next K letters w_1 .. w_K, h of the last letter read, sum of g modulo 3).
// The adversary only has to keep the letters tight.  X is the largest set of states from which, for every
// letter l that may follow w_K, there is an answer to w_1 (internal moves, then ADD w_1) that lands in
// (configuration', w_2 .. w_K l).  K = 0 is the game of lapgame2.
// Only the letters of LMASK are used (by the adversary and to build the configurations).
//
// usage: lapgame5 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT K LMASK [maxcfg=20000000] [verbose=0] [threads=1]
#include "lapn_core.h"
#include <cstdint>
#include <thread>
#include <atomic>
typedef uint64_t u64;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
int main(int argc, char **argv) {
    if (argc < 12) { fprintf(stderr, "usage: lapgame5 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT K LMASK [maxcfg] [verbose] [threads]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); MCAP = atoi(argv[5]);
    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]); int K = atoi(argv[10]); int LMASK = atoi(argv[11]);
    size_t maxcfg = argc > 12 ? (size_t)atoll(argv[12]) : 20000000; int verbose = argc > 13 ? atoi(argv[13]) : 0;
    int NT = argc > 14 ? atoi(argv[14]) : 1;
    std::string PW = argc > 15 ? argv[15] : "";      // periodic words (digits, separated by commas): which of them have an infinite run
    BUDG = 1; DUMPOK = 1;
    std::vector<int> letters; for (int l = 0; l < 6; l++) if ((LMASK >> l) & 1) letters.push_back(l);
    // ---- configurations
    std::unordered_map<std::string, int> id; std::vector<Cfg> cfgs;
    std::vector<int> jfrom, jto; std::vector<int> addt; int NJ = MCAP + 1;
    auto get = [&](const Cfg &c) { auto it = id.find(c); if (it != id.end()) return it->second; int k = (int)cfgs.size(); id.emplace(c, k); cfgs.push_back(c); return k; };
    { Cfg c; c.push_back((char)mklast(0, 0, 0, CINIT)); get(c); }
    for (size_t x = 0; x < cfgs.size(); x++) {
        if (cfgs.size() > maxcfg) { printf("more than %zu configurations: stopped\n", maxcfg); return 2; }
        Cfg cx = cfgs[x]; std::vector<Cfg> out; moves(cx, out);
        for (auto &d : out) { int y = get(d); jfrom.push_back((int)x); jto.push_back(y); }
        if (addt.size() < (x + 1) * 6 * NJ) addt.resize((x + 1) * 6 * NJ, -1);
        for (int letter : letters) { int h = letter / 3 + 1, g = letter % 3;
            for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_letter(cx, h, g, j, dd)) { int y = get(dd); addt[(x * 6 + letter) * NJ + j] = y; } } }
    }
    size_t N = cfgs.size(); addt.resize(N * 6 * NJ, -1);
    { std::unordered_map<std::string, int> empty; id.swap(empty); std::vector<Cfg> e2; cfgs.swap(e2); }
    size_t E = jfrom.size();
    std::vector<int> rhead(N + 1, 0), redge(E);
    for (size_t e = 0; e < E; e++) rhead[jto[e] + 1]++;
    for (size_t x = 0; x < N; x++) rhead[x + 1] += rhead[x];
    { std::vector<int> fp(rhead.begin(), rhead.end() - 1); for (size_t e = 0; e < E; e++) redge[fp[jto[e]]++] = jfrom[e]; }
    { std::vector<int> e1, e2; jfrom.swap(e1); jto.swap(e2); }
    if (!PW.empty()) {
        std::vector<char> P(N); std::vector<int> stq; stq.reserve(N);
        size_t st = 0;
        while (st < PW.size()) {
            size_t en = PW.find(',', st); if (en == std::string::npos) en = PW.size();
            std::string ws = PW.substr(st, en - st); st = en + 1;
            int L = (int)ws.size(); if (!L) continue;
            std::vector<std::vector<char> > A(L, std::vector<char>(N, 1));     // A[i]: alive before reading letter i
            bool changed = true; int iter = 0;
            while (changed) {
                changed = false; iter++;
                for (int i = L - 1; i >= 0; i--) {
                    int letter = ws[i] - 48; const std::vector<char> &T = A[(i + 1) % L];
                    stq.clear();
                    for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * 6 + letter) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && T[a[j]]) ok = 1; P[x] = ok; if (ok) stq.push_back((int)x); }
                    while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!P[y]) { P[y] = 1; stq.push_back(y); } } }
                    for (size_t x = 0; x < N; x++) if (A[i][x] && !P[x]) { A[i][x] = 0; changed = true; }
                }
            }
            size_t cnt = 0; for (size_t x = 0; x < N; x++) cnt += A[0][x];
            printf("periodic word %s: configurations with an infinite run %zu (rounds %d)" "%c", ws.c_str(), cnt, iter, 10); fflush(stdout);
        }
        return 0;
    }
    // ---- lookahead words
    std::vector<std::vector<int> > words; std::unordered_map<u64, int> wid;
    { std::vector<int> w(K, 0); std::vector<int> idx(K, 0);
      if (K == 0) { words.push_back(w); wid[0] = 0; }
      else { std::vector<int> pos(K, 0); int k = 0; pos[0] = -1;
          while (k >= 0) { pos[k]++; if (pos[k] >= (int)letters.size()) { k--; continue; } int l = letters[pos[k]]; if (k > 0 && !tightL(w[k - 1], l)) continue; w[k] = l;
              if (k < K - 1) { k++; pos[k] = -1; continue; }
              u64 c = 0; for (int i = 0; i < K; i++) c = c * 6 + w[i]; wid[c] = (int)words.size(); words.push_back(w); } } }
    size_t NW = words.size();
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d K=%d letters=%d: configurations %zu, internal moves %zu, lookahead words %zu\n",
           BMOD, KMOV, LEFT, LMAX, MCAP, RSTR, SMAX, CMAX, CINIT, K, LMASK, N, E, NW); fflush(stdout);
    // X[word][layer] as bytes: bit layer of X[word * N + cfg]
    auto layer = [&](int lh, int gr) { return (lh - 1) * 3 + gr; };
    std::vector<unsigned char> X(NW * N, 63);
    // a layer (lh, gr) is meaningful for word w only if w_1 is tight after lh (K >= 1)
    if (K >= 1) for (size_t wi = 0; wi < NW; wi++) { unsigned char mask = 0; int h = words[wi][0] / 3 + 1, g = words[wi][0] % 3; for (int lh = 1; lh <= 2; lh++) if (g <= lh && lh <= g + h) for (int gr = 0; gr < 3; gr++) mask |= (unsigned char)(1 << layer(lh, gr));
        for (size_t x = 0; x < N; x++) X[wi * N + x] = mask; }
    int iter = 0; bool changed = true;
    while (changed) {
        changed = false; iter++;
        std::vector<unsigned char> NX = X;
        std::atomic<size_t> next(0);
        auto work = [&]() {
            std::vector<char> P(N); std::vector<int> stq; stq.reserve(N);
            while (true) {
                size_t wi = next.fetch_add(1); if (wi >= NW) break;
                const std::vector<int> &w = words[wi];
                // candidates for the letter to answer and the letter revealed
                std::vector<int> firsts; if (K >= 1) firsts.push_back(w[0]); else firsts = letters;
                for (int first : firsts) {
                    int h = first / 3 + 1, g = first % 3;
                    for (int l : letters) {
                        if (K >= 1 && !tightL(w[K - 1], l)) continue;
                        if (K == 0 && l != first) continue;       // K = 0: the letter answered is the letter revealed
                        // target word
                        size_t tw = 0;
                        if (K >= 1) { u64 c = 0; for (int i = 1; i < K; i++) c = c * 6 + w[i]; c = c * 6 + l; auto it = wid.find(c); if (it == wid.end()) continue; tw = (size_t)it->second; }
                        for (int gr2 = 0; gr2 < 3; gr2++) {
                            unsigned char src = 0; int gr = ((gr2 - g) % 3 + 3) % 3;
                            for (int lh = 1; lh <= 2; lh++) if (g <= lh && lh <= g + h) src |= (unsigned char)(1 << layer(lh, gr));
                            if (!src) continue;
                            unsigned char tb = (unsigned char)(1 << layer(h, gr2));
                            const unsigned char *XT = &X[tw * N];
                            stq.clear();
                            for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * 6 + first) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && (XT[a[j]] & tb)) ok = 1; P[x] = ok; if (ok) stq.push_back((int)x); }
                            while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!P[y]) { P[y] = 1; stq.push_back(y); } } }
                            unsigned char *NXW = &NX[wi * N];
                            for (size_t x = 0; x < N; x++) if (!P[x] && (NXW[x] & src)) NXW[x] &= (unsigned char)~src;
                        }
                    }
                }
            }
        };
        std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(work); for (auto &t : th) t.join();
        size_t cnt = 0, rem = 0;
        for (size_t i = 0; i < NW * N; i++) { if (NX[i] != X[i]) { changed = true; rem += __builtin_popcount(X[i] ^ NX[i]); } cnt += __builtin_popcount(NX[i]); }
        X.swap(NX);
        if (verbose || !changed) printf("iteration %d: removed %zu, winning states %zu\n", iter, rem, cnt);
        fflush(stdout);
        if (!cnt) break;
    }
    size_t tot = 0; for (size_t i = 0; i < NW * N; i++) tot += __builtin_popcount(X[i]);
    printf("winning states %zu (of at most %zu)\n", tot, NW * N * 6);
    return 0;
}
