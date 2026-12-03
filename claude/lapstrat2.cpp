// A small closed strategy inside the safe set (compressed exact-code lap, lapn_core.h).
//
// Step 1  configurations and the safe set X (states (configuration, h_prev)), as in lapgame2.
// Step 2  a deterministic strategy: for a safe state and a tight letter, one answer in X.  Answers that were
//         already used are preferred, then a static order (PREF).  The states that the strategy can reach from
//         the seed are listed: a set Y with "every tight letter has an answer in Y".
// usage: lapstrat2 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT LU LS outfile [PREF=3] [maxcfg=14000000]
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
    if (argc < 13) { fprintf(stderr, "usage: lapstrat BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT seedword [PREF] [show] [maxcfg]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); MCAP = atoi(argv[5]);
    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]); int LU = atoi(argv[10]); int LS = atoi(argv[11]); const char *outfile = argv[12];
    int PREF = argc > 13 ? atoi(argv[13]) : 3;
    size_t maxcfg = argc > 14 ? (size_t)atoll(argv[14]) : 14000000;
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
    // ---- seeds: minimal prefixes with a safe state; one start state each
    struct Seed { std::string w; int c; int lh; };
    std::vector<Seed> seeds;
    {
        struct Node { std::vector<int> w; std::vector<int> set; };
        std::vector<Node> cur; { Node n; n.set.push_back(0); cur.push_back(n); }
        std::vector<int> tmp;
        for (int len = 1; len <= LU; len++) {
            std::vector<Node> nxt; size_t ns = 0;
            for (auto &nd : cur) {
                for (int letter = 0; letter < 6; letter++) {
                    if (!nd.w.empty() && !tightL(nd.w.back(), letter)) continue;
                    Node n2; n2.w = nd.w; n2.w.push_back(letter);
                    for (int x : nd.set) { succ(x, letter, tmp); n2.set.insert(n2.set.end(), tmp.begin(), tmp.end()); }
                    std::sort(n2.set.begin(), n2.set.end()); n2.set.erase(std::unique(n2.set.begin(), n2.set.end()), n2.set.end());
                    if (n2.set.empty()) continue;
                    int lh = letter / 3 + 1; int best = -1;
                    for (int x : n2.set) if (X[x] & (1 << (lh - 1))) { if (best < 0 || key(x) < key(best)) best = x; }
                    if (best >= 0) { Seed sd; for (int l : n2.w) sd.w.push_back((char)(48 + l)); sd.c = best; sd.lh = lh; seeds.push_back(sd); ns++; }
                    else nxt.push_back(std::move(n2));
                }
            }
            printf("prefixes of length %d: new seeds %zu, still without a safe state %zu\n", len, ns, nxt.size()); fflush(stdout);
            cur.swap(nxt);
        }
    }
    // ---- the global strategy and the states it reaches from all seeds
    std::unordered_map<u64, int> sid; std::vector<std::pair<int, int> > sts; std::vector<int> strans; std::deque<int> q;
    auto getst = [&](int c, int h) { u64 k = (u64)c * 4 + h; auto it = sid.find(k); if (it != sid.end()) return it->second; int v = (int)sts.size(); sid[k] = v; sts.push_back(std::make_pair(c, h)); strans.resize(sts.size() * 6, -1); q.push_back(v); return v; };
    std::vector<int> seedstate; for (auto &sd : seeds) seedstate.push_back(getst(sd.c, sd.lh));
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
    size_t NS = sts.size();
    printf("seeds %zu; states of the strategy reached from them: %zu\n", seeds.size(), NS); fflush(stdout);
    // dump: the strategy as an automaton, the seeds, and (below) for every ending the states that can finish it
    std::string dumpname = std::string(outfile) + ".aut"; FILE *fa = fopen(dumpname.c_str(), "w");
    fprintf(fa, "%zu %zu %d" "%c", NS, seeds.size(), LS, 10);
    for (size_t v = 0; v < NS; v++) { fprintf(fa, "%d", sts[v].second); for (int l = 0; l < 6; l++) fprintf(fa, " %d", strans[v * 6 + l]); fprintf(fa, "%c", 10); }
    for (size_t si = 0; si < seeds.size(); si++) fprintf(fa, "%s %d" "%c", seeds[si].w.c_str(), seedstate[si], 10);
    { std::string bits(NS, '0'); for (size_t v = 0; v < NS; v++) if (accepting(cfgs[sts[v].first])) bits[v] = '1'; }
    // which strategy states does each seed reach?
    std::unordered_map<int, std::vector<char> > reachmemo;
    auto reach = [&](int v0) -> const std::vector<char> & { auto it = reachmemo.find(v0); if (it != reachmemo.end()) return it->second; std::vector<char> r(NS, 0); std::vector<int> st2; st2.push_back(v0); r[v0] = 1;
        while (!st2.empty()) { int v = st2.back(); st2.pop_back(); for (int l = 0; l < 6; l++) { int t = strans[(size_t)v * 6 + l]; if (t >= 0 && !r[t]) { r[t] = 1; st2.push_back(t); } } }
        return reachmemo.emplace(v0, std::move(r)).first->second; };
    // ---- endings
    std::vector<char> acc0(N); for (size_t x = 0; x < N; x++) acc0[x] = accepting(cfgs[x]) ? 1 : 0; pre_star(acc0);
    std::vector<std::vector<char> > stack(LS + 1, std::vector<char>(N)); stack[0] = acc0;
    { std::string bits(NS, '0'); for (size_t v = 0; v < NS; v++) if (acc0[sts[v].first]) bits[v] = '1'; fprintf(fa, "E - %s" "%c", bits.c_str(), 10); }
    std::vector<int> word(LS, 0);
    struct Fr { int d; int next; }; std::vector<Fr> frames; frames.push_back({0, 0});
    std::vector<long long> goodlen(LS + 1, 0), wordslen(LS + 1, 0), seamlen(LS + 1, 0);
    struct Seam { std::string w; int ls; }; std::vector<Seam> seams;
    while (!frames.empty()) {
        int d = frames.back().d;
        if (frames.back().next > 5 || d == LS) { frames.pop_back(); continue; }
        int letter = frames.back().next++;
        if (d > 0 && !tightL(letter, word[LS - d])) continue;
        word[LS - d - 1] = letter;
        { std::vector<char> &S2 = stack[d]; std::vector<char> &P2 = stack[d + 1];
          for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * 6 + letter) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && S2[a[j]]) ok = 1; P2[x] = ok; }
          pre_star(P2); }
        int h1 = letter / 3 + 1, g1 = letter % 3;
        std::vector<char> failv(NS, 0); size_t fail = 0;
        for (size_t v = 0; v < NS; v++) { if (!(g1 <= sts[v].second && sts[v].second <= g1 + h1)) continue; if (!stack[d + 1][sts[v].first]) { failv[v] = 1; fail++; } }
        wordslen[d + 1]++; if (!fail) goodlen[d + 1]++;
        std::string us; for (int i = LS - d - 1; i < LS; i++) us.push_back((char)(48 + word[i]));
        { std::string bits(NS, '0'); for (size_t v = 0; v < NS; v++) if (stack[d + 1][sts[v].first]) bits[v] = '1'; fprintf(fa, "E %s %s" "%c", us.c_str(), bits.c_str(), 10); }
        int ulast = word[LS - 1];
        for (size_t si = 0; si < seeds.size(); si++) {
            if (!tightL(ulast, seeds[si].w[0] - 48)) continue;
            bool ok = true;
            if (fail) { const std::vector<char> &r = reach(seedstate[si]); for (size_t v = 0; v < NS && ok; v++) if (r[v] && failv[v]) ok = false; }
            if (ok) { seams.push_back({us + seeds[si].w, d + 1}); seamlen[d + 1]++; }
        }
        frames.push_back({d + 1, 0});
    }
    fclose(fa);
    for (int l = 1; l <= LS; l++) printf("endings of length %d: %lld words, finished from every state: %lld, seams %lld\n", l, wordslen[l], goodlen[l], seamlen[l]);
    std::sort(seams.begin(), seams.end(), [](const Seam &a, const Seam &b) { if (a.w.size() != b.w.size()) return a.w.size() < b.w.size(); return a.w < b.w; });
    FILE *fo = fopen(outfile, "w"); long long kept = 0;
    { std::vector<std::unordered_set<std::string> > mins(64); std::string last;
      for (auto &sm : seams) {
          if (sm.w == last) continue; last = sm.w;
          bool has = false; int len = (int)sm.w.size();
          for (int l = 1; l < len && !has; l++) { if (mins[l].empty()) continue; for (int st = 0; st + l <= len && !has; st++) if (mins[l].count(sm.w.substr(st, l))) has = true; }
          if (has) continue;
          mins[len].insert(sm.w); kept++;
          if (fo) fprintf(fo, "%s %d\n", sm.w.c_str(), sm.ls);
      } }
    if (fo) fclose(fo);
    printf("universal seams found %zu, written (containing no shorter one) %lld\n", seams.size(), kept);
    return 0;
}
