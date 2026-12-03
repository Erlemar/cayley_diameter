// A certificate for tight rings: an explicit online strategy for the lap and an explicit way to finish.
// Model: lapn2_core.h (compressed exact-code lap, clean drops, second-lap tokens).
//
// Lap 1.  X = largest set of states (configuration, h_prev) such that the configuration can be finished (see lap
//         2) and every tight letter has an answer in X.  From a seed in X a closed strategy Y is extracted: one
//         answer per state and letter; answers already in use are preferred.
// Lap 2.  When all letters are read, the lap goes on into the part that is already done.  There every token is a
//         zero or a right-mover that has left the list with a code divisible by 3; with clean drops these
//         right-movers come in the order of their targets, so each one enters with the least target.  A lap 2
//         letter is such a right-mover with 0, 1 or 2 zeros on its right (three zeros more can be dumped).
//         They bring no credit.  rank 0: the list can be completed by internal moves (all codes divisible by 3
//         and a packet).  rank k: for both tokens there is an answer of rank < k.  A configuration with a rank
//         is finished after at most rank tokens, whatever they are.
// Output: the seed run, the strategy with the internal moves of every answer (as the list of configurations
// passed), and the finishing table for every configuration that the strategy and lap 2 can reach.
// cert_check.py reads this file, checks every step against its own copy of the rules and replays rings on real
// tokens.
//
// usage: lapcert BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT seedword outfile [PREF=3] [maxcfg=20000000]
#include "lapn2_core.h"
#include <cstdint>
#include <deque>
typedef uint64_t u64;
static const int NTOK = 9;      // 0..5 letters; 6, 7, 8: a right-mover of lap 2 with 0, 1, 2 zeros on its right
static std::string hexs(const Cfg &c) { static const char *d = "0123456789abcdef"; std::string s; for (unsigned char ch : c) { s.push_back(d[ch >> 4]); s.push_back(d[ch & 15]); } return s; }
int main(int argc, char **argv) {
    if (argc < 12) { fprintf(stderr, "usage: lapcert BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT seedword outfile [PREF] [maxcfg]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); MCAP = atoi(argv[5]);
    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]); std::string seedw = argv[10]; const char *outfile = argv[11];
    int PREF = argc > 12 ? atoi(argv[12]) : 3; size_t maxcfg = argc > 13 ? (size_t)atoll(argv[13]) : 20000000;
    int STRIPLEN = argc > 14 ? atoi(argv[14]) : 0;   // > 0: survey of all landing strips of that many lap 2 letters, then stop
    BUDG = 1; DUMPOK = 1; CLEAN = 1;
    std::unordered_map<std::string, int> id; std::vector<Cfg> cfgs;
    std::vector<int> jfrom, jto; std::vector<int> addt; int NJ = MCAP + 1;
    auto get = [&](const Cfg &c) { auto it = id.find(c); if (it != id.end()) return it->second; int k = (int)cfgs.size(); id.emplace(c, k); cfgs.push_back(c); return k; };
    { Cfg c; c.push_back((char)mklast(0, 0, 0, CINIT)); get(c); }
    for (size_t x = 0; x < cfgs.size(); x++) {
        if (cfgs.size() > maxcfg) { printf("more than %zu configurations: stopped\n", maxcfg); return 2; }
        Cfg cx = cfgs[x]; std::vector<Cfg> out; moves(cx, out);
        for (auto &d : out) { int y = get(d); jfrom.push_back((int)x); jto.push_back(y); }
        if (addt.size() < (x + 1) * NTOK * NJ) addt.resize((x + 1) * NTOK * NJ, -1);
        for (int letter = 0; letter < 6; letter++) { int h = letter / 3 + 1, g = letter % 3;
            for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_letter(cx, h, g, j, dd)) { int y = get(dd); addt[(x * NTOK + letter) * NJ + j] = y; } } }
        for (int g = 0; g < 3; g++) for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_done(cx, g, j, dd)) { int y = get(dd); addt[(x * NTOK + 6 + g) * NJ + j] = y; } }
    }
    size_t N = cfgs.size(); addt.resize(N * NTOK * NJ, -1);
    { std::unordered_map<std::string, int> empty; id.swap(empty); }
    size_t E = jfrom.size();
    std::vector<int> rhead(N + 1, 0), redge(E), fhead(N + 1, 0), fedge(E);
    for (size_t e = 0; e < E; e++) { rhead[jto[e] + 1]++; fhead[jfrom[e] + 1]++; }
    for (size_t x = 0; x < N; x++) { rhead[x + 1] += rhead[x]; fhead[x + 1] += fhead[x]; }
    { std::vector<int> fp(rhead.begin(), rhead.end() - 1), fq(fhead.begin(), fhead.end() - 1);
      for (size_t e = 0; e < E; e++) { redge[fp[jto[e]]++] = jfrom[e]; fedge[fq[jfrom[e]]++] = jto[e]; } }
    { std::vector<int> e1, e2; jfrom.swap(e1); jto.swap(e2); }
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d clean drops: configurations %zu, internal moves %zu\n", BMOD, KMOV, LEFT, LMAX, MCAP, RSTR, SMAX, CMAX, CINIT, N, E); fflush(stdout);
    std::vector<int> stq; stq.reserve(N);
    auto pre_star = [&](std::vector<char> &P) {
        stq.clear(); for (size_t x = 0; x < N; x++) if (P[x]) stq.push_back((int)x);
        while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!P[y]) { P[y] = 1; stq.push_back(y); } } }
    };
    auto pre_tok = [&](int tok, const std::vector<char> &S, std::vector<char> &P) {
        for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * NTOK + tok) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && S[a[j]]) ok = 1; P[x] = ok; }
        pre_star(P);
    };
    if (STRIPLEN > 0) {
        // pure safety with clean drops
        std::vector<unsigned char> XS(N, 3);
        auto gfp = [&](std::vector<unsigned char> &X0) { std::vector<char> P(N), S(N); bool changed = true;
            while (changed) { changed = false; std::vector<unsigned char> NX = X0;
                for (int letter = 0; letter < 6; letter++) { int h = letter / 3 + 1, g = letter % 3; unsigned char src = 0;
                    for (int lh = 1; lh <= 2; lh++) if (g <= lh && lh <= g + h) src |= (unsigned char)(1 << (lh - 1));
                    unsigned char tb = (unsigned char)(1 << (h - 1)); bool any = false;
                    for (size_t x = 0; x < N; x++) { S[x] = (X0[x] & tb) ? 1 : 0; any |= S[x]; }
                    if (any) pre_tok(letter, S, P); else std::fill(P.begin(), P.end(), 0);
                    for (size_t x = 0; x < N; x++) if (!P[x] && (NX[x] & src)) NX[x] &= (unsigned char)~src; }
                for (size_t x = 0; x < N; x++) if (NX[x] != X0[x]) { changed = true; break; }
                X0.swap(NX); }
            size_t cnt = 0; for (size_t x = 0; x < N; x++) cnt += __builtin_popcount(X0[x]); return cnt; };
        size_t c0 = gfp(XS); printf("safe states (clean drops): %zu" "%c", c0, 10); fflush(stdout);
        std::vector<char> A0(N); for (size_t x = 0; x < N; x++) A0[x] = accepting(cfgs[x]) ? 1 : 0; pre_star(A0);
        int total = 1; for (int i = 0; i < STRIPLEN; i++) total *= 3;
        for (int code = 0; code < total; code++) {
            std::vector<int> gs(STRIPLEN); int cc = code; for (int i = STRIPLEN - 1; i >= 0; i--) { gs[i] = cc % 3; cc /= 3; }
            std::vector<char> R = A0, R2(N);
            for (int i = STRIPLEN - 1; i >= 0; i--) { pre_tok(6 + gs[i], R, R2); R.swap(R2); }
            size_t rc = 0; for (size_t x = 0; x < N; x++) rc += R[x];
            std::vector<unsigned char> X0 = XS; for (size_t x = 0; x < N; x++) if (!R[x]) X0[x] = 0;
            size_t c1 = gfp(X0);
            printf("strip"); for (int g : gs) printf(" %d", g); printf(": can finish %zu, safe and always able to finish %zu" "%c", rc, c1, 10); fflush(stdout);
        }
        return 0;
    }
    // ---- lap 2: ranks
    std::vector<char> isacc(N, 0); for (size_t x = 0; x < N; x++) isacc[x] = accepting(cfgs[x]) ? 1 : 0;
    std::vector<int> rank(N, -1);
    { std::vector<char> W = isacc; pre_star(W); size_t c0 = 0; for (size_t x = 0; x < N; x++) if (W[x]) { rank[x] = 0; c0++; }
      printf("lap 2: rank 0 (can be completed at once): %zu configurations\n", c0);
      std::vector<char> P6(N), P7(N), P8(N);
      for (int k = 1; k < 200; k++) {
          pre_tok(6, W, P6); pre_tok(7, W, P7); pre_tok(8, W, P8); size_t add = 0;
          for (size_t x = 0; x < N; x++) if (!W[x] && P6[x] && P7[x] && P8[x]) { rank[x] = k; add++; }
          for (size_t x = 0; x < N; x++) if (rank[x] == k) W[x] = 1;
          printf("lap 2: rank %d: %zu configurations\n", k, add); fflush(stdout);
          if (!add) break;
      } }
    // ---- lap 1: safe set inside the ranked configurations
    std::vector<unsigned char> X(N, 0); for (size_t x = 0; x < N; x++) if (rank[x] >= 0) X[x] = 3;
    { std::vector<char> P(N), S(N); bool changed = true; int rounds = 0;
      while (changed) { changed = false; rounds++; std::vector<unsigned char> NX = X;
          for (int letter = 0; letter < 6; letter++) { int h = letter / 3 + 1, g = letter % 3; unsigned char src = 0;
              for (int lh = 1; lh <= 2; lh++) if (g <= lh && lh <= g + h) src |= (unsigned char)(1 << (lh - 1));
              unsigned char tb = (unsigned char)(1 << (h - 1));
              for (size_t x = 0; x < N; x++) S[x] = (X[x] & tb) ? 1 : 0;
              pre_tok(letter, S, P);
              for (size_t x = 0; x < N; x++) if (!P[x] && (NX[x] & src)) NX[x] &= (unsigned char)~src; }
          for (size_t x = 0; x < N; x++) if (NX[x] != X[x]) { changed = true; break; }
          X.swap(NX); }
      size_t cnt = 0; for (size_t x = 0; x < N; x++) cnt += __builtin_popcount(X[x]);
      printf("lap 1: safe states that can always be finished: %zu (%d rounds)\n", cnt, rounds); fflush(stdout);
      if (!cnt) return 0; }
    // ---- closures with parents
    std::vector<int> mark(N, 0), par(N, -1); int stamp = 0; std::vector<int> cl;
    auto closure = [&](int c) { cl.clear(); stamp++; cl.push_back(c); mark[c] = stamp; par[c] = -1;
        for (size_t i = 0; i < cl.size(); i++) { int x = cl[i]; for (int e = fhead[x]; e < fhead[x + 1]; e++) { int y = fedge[e]; if (mark[y] != stamp) { mark[y] = stamp; par[y] = x; cl.push_back(y); } } } };
    auto path_to = [&](int x) { std::vector<int> p; for (int y = x; y >= 0; y = par[y]) p.push_back(y); std::reverse(p.begin(), p.end()); return p; };
    auto key = [&](int c) -> long long {
        const Cfg &s = cfgs[c]; int len = (int)s.size() - 1; unsigned char lb = (unsigned char)s[len]; int nb = 0, needy = 0;
        for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)s[i]; if (isbig(t)) { nb++; if (bcm(t)) needy++; } }
        int cr = crof(lb), m = mof(lb);
        switch (PREF) {
            case 1: return ((long long)(7 - cr) * 100 + len) * 100 + nb;
            case 2: return ((long long)needy * 100 + len) * 100 + (7 - cr);
            case 3: return ((long long)nb * 100 + len) * 100 + (7 - cr);
            case 4: return ((long long)(3 - m) * 100 + len) * 100 + (7 - cr);
            default: return ((long long)len * 100 + (7 - cr)) * 100 + nb;
        }
    };
    FILE *fo = fopen(outfile, "w");
    fprintf(fo, "PARAM %d %d %d %d %d %d %d %d %d\n", BMOD, KMOV, LEFT, LMAX, MCAP, RSTR, SMAX, CMAX, CINIT);
    // ---- seed run: breadth first over (letters read, configuration)
    int seed = -1, seedlh = 0;
    {
        int L = (int)seedw.size(); std::vector<std::unordered_map<int, std::pair<int, int> > > from(L + 1);      // config -> (previous config at the level, j) ; level i = after i letters
        std::vector<std::vector<int> > lev(L + 1); lev[0].push_back(0);
        std::vector<std::unordered_map<int, std::vector<int> > > ipath(L + 1);
        for (int i = 0; i < L; i++) { int letter = seedw[i] - 48;
            for (int c : lev[i]) { closure(c);
                for (int x : cl) { const int *a = &addt[((size_t)x * NTOK + letter) * NJ]; for (int j = 0; j < NJ; j++) if (a[j] >= 0 && !from[i + 1].count(a[j])) { from[i + 1][a[j]] = std::make_pair(c, j); ipath[i + 1][a[j]] = path_to(x); lev[i + 1].push_back(a[j]); } } } }
        seedlh = (seedw.back() - 48) / 3 + 1;
        for (int x : lev[L]) if (X[x] & (1 << (seedlh - 1))) { if (seed < 0 || key(x) < key(seed)) seed = x; }
        if (seed < 0) { printf("no safe state after the seed word\n"); fclose(fo); return 0; }
        // back
        std::vector<std::string> lines; int cur = seed;
        for (int i = L; i >= 1; i--) { auto pr = from[i][cur]; std::string ln = "A"; ln += std::to_string(seedw[i - 1] - 48) + " " + std::to_string(pr.second) + " " + hexs(cfgs[cur]); lines.push_back(ln);
            const std::vector<int> &ip = ipath[i][cur]; for (int q = (int)ip.size() - 1; q >= 1; q--) lines.push_back("I " + hexs(cfgs[ip[q]]));
            cur = pr.first; }
        fprintf(fo, "SEED %s %d %s\n", seedw.c_str(), seedlh, hexs(cfgs[0]).c_str());
        for (int q = (int)lines.size() - 1; q >= 0; q--) fprintf(fo, "  %s\n", lines[q].c_str());
    }
    // ---- closed strategy
    std::unordered_map<u64, int> sid; std::vector<std::pair<int, int> > sts; std::deque<int> q;
    auto getst = [&](int c, int h) { u64 k = (u64)c * 4 + h; auto it = sid.find(k); if (it != sid.end()) return it->second; int v = (int)sts.size(); sid[k] = v; sts.push_back(std::make_pair(c, h)); q.push_back(v); return v; };
    getst(seed, seedlh);
    std::vector<std::string> tlines; size_t maxpath = 0;
    while (!q.empty()) {
        int v = q.front(); q.pop_front(); int c = sts[v].first, h0 = sts[v].second;
        closure(c);
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3; if (!(g <= h0 && h0 <= g + h)) continue;
            int best = -1, bx = -1, bj = -1; bool bestused = false; long long bk = 0;
            for (int x : cl) { const int *a = &addt[((size_t)x * NTOK + letter) * NJ]; for (int j = 0; j < NJ; j++) { int y = a[j]; if (y < 0 || !(X[y] & (1 << (h - 1)))) continue;
                bool used = sid.count((u64)y * 4 + h) > 0; long long k = key(y);
                if (best < 0 || (used && !bestused) || (used == bestused && k < bk)) { best = y; bx = x; bj = j; bestused = used; bk = k; } } }
            if (best < 0) { printf("ERROR: no safe answer\n"); return 1; }
            std::vector<int> ip = path_to(bx); if (ip.size() > maxpath) maxpath = ip.size();
            int t = getst(best, h);
            std::string ln = "T " + std::to_string(v) + " " + std::to_string(letter) + " " + std::to_string(t) + " " + std::to_string(bj);
            for (size_t i = 1; i < ip.size(); i++) ln += " " + hexs(cfgs[ip[i]]);
            tlines.push_back(ln);
        }
    }
    for (size_t v = 0; v < sts.size(); v++) fprintf(fo, "S %zu %d %s\n", v, sts[v].second, hexs(cfgs[sts[v].first]).c_str());
    for (auto &ln : tlines) fprintf(fo, "%s\n", ln.c_str());
    printf("closed strategy from the seed after %s: %zu states, %zu answers, longest answer %zu internal moves\n", seedw.c_str(), sts.size(), tlines.size(), maxpath ? maxpath - 1 : 0);
    // ---- lap 2 table for everything reachable
    std::unordered_map<int, int> eid; std::deque<int> eq; int maxrank = 0; size_t ecount = 0, glines = 0;
    auto gete = [&](int c) { if (!eid.count(c)) { eid[c] = 1; eq.push_back(c); } };
    for (auto &s : sts) gete(s.first);
    while (!eq.empty()) {
        int c = eq.front(); eq.pop_front(); ecount++; int r = rank[c]; if (r > maxrank) maxrank = r;
        if (r < 0) { printf("ERROR: unranked configuration in lap 2\n"); return 1; }
        closure(c);
        if (r == 0) {
            int tgt = -1; for (int x : cl) if (isacc[x]) { tgt = x; break; }
            std::vector<int> ip = path_to(tgt);
            fprintf(fo, "F %s", hexs(cfgs[c]).c_str()); for (size_t i = 1; i < ip.size(); i++) fprintf(fo, " %s", hexs(cfgs[ip[i]]).c_str()); fprintf(fo, "\n");
            continue;
        }
        for (int tok = 6; tok <= 8; tok++) {
            int best = -1, bx = -1, bj = -1; long long bk = 0;
            for (int x : cl) { const int *a = &addt[((size_t)x * NTOK + tok) * NJ]; for (int j = 0; j < NJ; j++) { int y = a[j]; if (y < 0 || rank[y] < 0 || rank[y] >= r) continue;
                long long k = (long long)rank[y] * 1000000000LL + (eid.count(y) ? 0 : 500000000LL) + key(y);
                if (best < 0 || k < bk) { best = y; bx = x; bj = j; bk = k; } } }
            if (best < 0) { printf("ERROR: no answer in lap 2\n"); return 1; }
            std::vector<int> ip = path_to(bx);
            fprintf(fo, "G %s %d %d %d", hexs(cfgs[c]).c_str(), r, tok, bj); for (size_t i = 1; i < ip.size(); i++) fprintf(fo, " %s", hexs(cfgs[ip[i]]).c_str()); fprintf(fo, " %s\n", hexs(cfgs[best]).c_str());
            glines++; gete(best);
        }
    }
    fclose(fo);
    printf("lap 2 table: %zu configurations, largest rank %d\n", ecount, maxrank);
    return 0;
}
