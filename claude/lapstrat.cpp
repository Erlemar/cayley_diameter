// A small closed strategy inside the safe set (compressed exact-code lap, lapn_core.h).
//
// Step 1  configurations and the safe set X (states (configuration, h_prev)), as in lapgame2.
// Step 2  a deterministic strategy: for a safe state and a tight letter, one answer in X.  Answers that were
//         already used are preferred, then a static order (PREF).  The states that the strategy can reach from
//         the seed are listed: a set Y with "every tight letter has an answer in Y".
// usage: lapstrat BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT seedword [PREF=0] [show=0] [maxcfg=14000000] [LS=0]
//   seedword: digits of a prefix; the seed is the best safe state after it (all runs from the empty list)
#include "lapn_core.h"
#include <cstdint>
#include <deque>
typedef uint64_t u64;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static std::string show_cfg(const Cfg &c) {
    std::string s; int len = (int)c.size() - 1; unsigned char lb = (unsigned char)c[len];
    for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)c[i]; char buf[16];
        if (isbig(t)) snprintf(buf, sizeof(buf), "R%d%c ", bcm(t), (char)('a' + brank(t))); else snprintf(buf, sizeof(buf), "%d ", (int)t);
        s += buf; }
    char buf[64]; snprintf(buf, sizeof(buf), "| store %d, credit %d%s%s", mof(lb), crof(lb), pkof(lb) ? ", packet" : "", tzof(lb) ? (tzof(lb) == 1 ? ", 1 zero behind" : ", 2 zeros behind") : "");
    return s + buf;
}
int main(int argc, char **argv) {
    if (argc < 11) { fprintf(stderr, "usage: lapstrat BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT seedword [PREF] [show] [maxcfg]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); MCAP = atoi(argv[5]);
    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]); std::string seedw = argv[10];
    int PREF = argc > 11 ? atoi(argv[11]) : 0; int show = argc > 12 ? atoi(argv[12]) : 0;
    size_t maxcfg = argc > 13 ? (size_t)atoll(argv[13]) : 14000000;
    int LS = argc > 14 ? atoi(argv[14]) : 0;        // endings up to this length: which of them can be finished from every state of the strategy
    BUDG = 1; DUMPOK = 1;
    std::unordered_map<std::string, int> id; std::vector<Cfg> cfgs;
    std::vector<int> jfrom, jto; std::vector<int> addt; int NJ = MCAP + 1;
    auto get = [&](const Cfg &c) { auto it = id.find(c); if (it != id.end()) return it->second; int k = (int)cfgs.size(); id.emplace(c, k); cfgs.push_back(c); return k; };
    { Cfg c; c.push_back((char)mklast(0, 0, 0, CINIT)); get(c); }
    for (size_t x = 0; x < cfgs.size(); x++) {
        if (cfgs.size() > maxcfg) { printf("more than %zu configurations: stopped\n", maxcfg); return 2; }
        Cfg cx = cfgs[x]; std::vector<Cfg> out; moves(cx, out);
        for (auto &d : out) { int y = get(d); jfrom.push_back((int)x); jto.push_back(y); }
        if (addt.size() < (x + 1) * 6 * NJ) addt.resize((x + 1) * 6 * NJ, -1);
        for (int letter = 0; letter < 6; letter++) { int h = letter / 3 + 1, g = letter % 3;
            for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_letter(cx, h, g, j, dd)) { int y = get(dd); addt[(x * 6 + letter) * NJ + j] = y; } } }
    }
    size_t N = cfgs.size(); addt.resize(N * 6 * NJ, -1);
    { std::unordered_map<std::string, int> empty; id.swap(empty); }
    size_t E = jfrom.size();
    std::vector<int> rhead(N + 1, 0), redge(E), fhead(N + 1, 0), fedge(E);
    for (size_t e = 0; e < E; e++) { rhead[jto[e] + 1]++; fhead[jfrom[e] + 1]++; }
    for (size_t x = 0; x < N; x++) { rhead[x + 1] += rhead[x]; fhead[x + 1] += fhead[x]; }
    { std::vector<int> fp(rhead.begin(), rhead.end() - 1), fq(fhead.begin(), fhead.end() - 1);
      for (size_t e = 0; e < E; e++) { redge[fp[jto[e]]++] = jfrom[e]; fedge[fq[jfrom[e]]++] = jto[e]; } }
    { std::vector<int> e1, e2; jfrom.swap(e1); jto.swap(e2); }
    std::vector<int> stq; stq.reserve(N);
    auto pre_star = [&](std::vector<char> &P) {
        stq.clear(); for (size_t x = 0; x < N; x++) if (P[x]) stq.push_back((int)x);
        while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!P[y]) { P[y] = 1; stq.push_back(y); } } }
    };
    // safe set, bits: lasth - 1
    std::vector<unsigned char> X(N, 3);
    { std::vector<char> P(N), S(N); bool changed = true;
      while (changed) { changed = false; std::vector<unsigned char> NX = X;
          for (int letter = 0; letter < 6; letter++) { int h = letter / 3 + 1, g = letter % 3; unsigned char src = 0;
              for (int lh = 1; lh <= 2; lh++) if (g <= lh && lh <= g + h) src |= (unsigned char)(1 << (lh - 1));
              unsigned char tb = (unsigned char)(1 << (h - 1));
              for (size_t x = 0; x < N; x++) S[x] = (X[x] & tb) ? 1 : 0;
              for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * 6 + letter) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && S[a[j]]) ok = 1; P[x] = ok; }
              pre_star(P);
              for (size_t x = 0; x < N; x++) if (!P[x] && (NX[x] & src)) NX[x] &= (unsigned char)~src; }
          for (size_t x = 0; x < N; x++) if (NX[x] != X[x]) { changed = true; break; }
          X.swap(NX); } }
    size_t cnt = 0; for (size_t x = 0; x < N; x++) cnt += __builtin_popcount(X[x]);
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d: configurations %zu, safe states %zu\n", BMOD, KMOV, LEFT, LMAX, MCAP, RSTR, SMAX, CMAX, CINIT, N, cnt); fflush(stdout);
    if (!cnt) return 0;
    std::vector<int> mark(N, 0); int stamp = 0;
    auto succ = [&](int c, int letter, std::vector<int> &out) {
        std::vector<int> cl; stamp++; cl.push_back(c); mark[c] = stamp;
        for (size_t i = 0; i < cl.size(); i++) { int x = cl[i]; for (int e = fhead[x]; e < fhead[x + 1]; e++) { int y = fedge[e]; if (mark[y] != stamp) { mark[y] = stamp; cl.push_back(y); } } }
        out.clear();
        for (int x : cl) { const int *a = &addt[((size_t)x * 6 + letter) * NJ]; for (int j = 0; j < NJ; j++) if (a[j] >= 0) out.push_back(a[j]); }
        std::sort(out.begin(), out.end()); out.erase(std::unique(out.begin(), out.end()), out.end());
    };
    // static preference: smaller key is better
    auto key = [&](int c) -> long long {
        const Cfg &s = cfgs[c]; int len = (int)s.size() - 1; unsigned char lb = (unsigned char)s[len]; int nb = 0, nz = 0, needy = 0;
        for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)s[i]; if (isbig(t)) { nb++; if (bcm(t)) needy++; } else if (t == 0) nz++; }
        int cr = crof(lb), m = mof(lb);
        switch (PREF) {
            case 1: return ((long long)(7 - cr) * 100 + len) * 100 + nb;                 // credit first
            case 2: return ((long long)needy * 100 + len) * 100 + (7 - cr);              // few needy right-movers first
            case 3: return ((long long)nb * 100 + len) * 100 + (7 - cr);                 // few right-movers first
            case 4: return ((long long)(3 - m) * 100 + len) * 100 + (7 - cr);            // keep the store full
            default: return ((long long)len * 100 + (7 - cr)) * 100 + nb;                // short list first
        }
    };
    // seed
    std::vector<int> cur; cur.push_back(0); int lh = 0;
    for (char ch : seedw) { int letter = ch - 48; std::vector<int> nx, tmp; for (int x : cur) { succ(x, letter, tmp); nx.insert(nx.end(), tmp.begin(), tmp.end()); } std::sort(nx.begin(), nx.end()); nx.erase(std::unique(nx.begin(), nx.end()), nx.end()); cur.swap(nx); lh = letter / 3 + 1; }
    int seed = -1; for (int x : cur) if (X[x] & (1 << (lh - 1))) { if (seed < 0 || key(x) < key(seed)) seed = x; }
    if (seed < 0) { printf("no safe state after the seed word\n"); return 0; }
    // closed strategy
    std::unordered_map<u64, int> sid; std::vector<std::pair<int, int> > sts; std::vector<int> strans; std::deque<int> q;
    auto getst = [&](int c, int h) { u64 k = (u64)c * 4 + h; auto it = sid.find(k); if (it != sid.end()) return it->second; int v = (int)sts.size(); sid[k] = v; sts.push_back(std::make_pair(c, h)); strans.resize(sts.size() * 6, -1); q.push_back(v); return v; };
    getst(seed, lh);
    std::vector<int> opts;
    while (!q.empty()) {
        int v = q.front(); q.pop_front(); int c = sts[v].first, h0 = sts[v].second;
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3; if (!(g <= h0 && h0 <= g + h)) continue;
            succ(c, letter, opts);
            int best = -1; bool bestused = false; long long bk = 0;
            for (int y : opts) { if (!(X[y] & (1 << (h - 1)))) continue; bool used = sid.count((u64)y * 4 + h) > 0; long long k = key(y);
                if (best < 0 || (used && !bestused) || (used == bestused && k < bk)) { best = y; bestused = used; bk = k; } }
            if (best < 0) { printf("ERROR: no safe answer\n"); return 1; }
            int t = getst(best, h); strans[(size_t)v * 6 + letter] = t;
        }
    }
    size_t maxlen = 0; std::vector<long long> bylen(32, 0), bycr(8, 0);
    for (auto &s : sts) { const Cfg &c = cfgs[s.first]; size_t len = c.size() - 1; if (len > maxlen) maxlen = len; bylen[len]++; bycr[crof((unsigned char)c[len])]++; }
    printf("seed after %s: %s\n", seedw.c_str(), show_cfg(cfgs[seed]).c_str());
    printf("closed strategy (preference %d): %zu states, longest list %zu\n", PREF, sts.size(), maxlen);
    printf("  by list length:"); for (int i = 0; i < 32; i++) if (bylen[i]) printf(" %d:%lld", i, bylen[i]); printf("\n  by credit:"); for (int i = 0; i < 8; i++) if (bycr[i]) printf(" %d:%lld", i, bycr[i]); printf("\n");
    for (size_t v = 0; v < sts.size() && (long long)v < show; v++) {
        printf("  %4zu  after h=%d  %s   ->", v, sts[v].second, show_cfg(cfgs[sts[v].first]).c_str());
        for (int l = 0; l < 6; l++) if (strans[v * 6 + l] >= 0) printf(" (%d;%d):%d", l / 3 + 1, l % 3, strans[v * 6 + l]);
        printf("\n");
    }
    if (LS > 0) {
        std::vector<char> acc0(N); for (size_t x = 0; x < N; x++) acc0[x] = accepting(cfgs[x]) ? 1 : 0; pre_star(acc0);
        { size_t f0 = 0; for (auto &st : sts) if (!acc0[st.first]) f0++; printf("endings: empty ending fails for %zu of %zu states\n", f0, sts.size()); }
        long long good = 0, words = 0; size_t bestfail = sts.size(); std::string bestw;
        std::vector<std::vector<char> > stack(LS + 1, std::vector<char>(N)); stack[0] = acc0;
        std::vector<int> word(LS, 0);
        // depth first over words built from the end: stack[d] = R for the suffix of length d
        struct Fr { int d; int next; }; std::vector<Fr> frames; frames.push_back({0, 0});
        std::vector<long long> goodlen(LS + 1, 0), wordslen(LS + 1, 0);
        while (!frames.empty()) {
            int d = frames.back().d;
            if (frames.back().next > 5 || d == LS) { frames.pop_back(); continue; }
            int letter = frames.back().next++;
            if (d > 0 && !tightL(letter, word[LS - d])) continue;
            word[LS - d - 1] = letter;
            { std::vector<char> &S2 = stack[d]; std::vector<char> &P2 = stack[d + 1];
              for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * 6 + letter) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && S2[a[j]]) ok = 1; P2[x] = ok; }
              pre_star(P2); }
            // the word is word[LS-d-1 .. LS-1], length d + 1
            int h1 = letter / 3 + 1, g1 = letter % 3; size_t fail = 0, appl = 0;
            for (auto &st : sts) { if (!(g1 <= st.second && st.second <= g1 + h1)) continue; appl++; if (!stack[d + 1][st.first]) fail++; }
            words++; wordslen[d + 1]++;
            if (fail == 0 && appl > 0) { good++; goodlen[d + 1]++; if (good <= 40) { printf("  ending that every state can finish:"); for (int i = LS - d - 1; i < LS; i++) printf(" %d;%d", word[i] / 3 + 1, word[i] % 3); printf("   (%zu states)\n", appl); } }
            if (appl > 0 && fail < bestfail) { bestfail = fail; bestw.clear(); for (int i = LS - d - 1; i < LS; i++) { bestw += std::to_string(word[i] / 3 + 1) + ";" + std::to_string(word[i] % 3) + " "; } }
            frames.push_back({d + 1, 0});
        }
        for (int l = 1; l <= LS; l++) printf("endings of length %d: %lld words, finished from every state: %lld\n", l, wordslen[l], goodlen[l]);
        printf("best ending: %s fails for %zu states\n", bestw.c_str(), bestfail);
    }
    return 0;
}
