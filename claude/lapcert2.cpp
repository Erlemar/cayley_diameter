// Universal prefixes with a leftover, checked on a deterministic strategy (compressed exact-code lap).
//
// 1  Configurations, safe set X (every tight letter has an answer in X), one fixed answer per safe state and
//    letter (the "strategy"; answers already in use are preferred).
// 2  For a prefix sigma: every run over sigma from the empty list, and every way to FREEZE a suffix of the list
//    at the end of sigma (the leftover: zeros and right-movers that are left as they are, with larger targets
//    than the right-movers that stay).  An option is (leftover, zeros dropped before it, safe configuration of
//    the rest).
// 3  After the last letter of the ring the image of the leftover stands just left of the list.  The lap is
//    complete for an option if (leftover, the dropped zeros, the stored zeros, the list) can be brought, by
//    internal moves alone, to "every code divisible by 3 and a packet".
// 4  sigma is a universal prefix if there are options o_1 .. o_m such that for EVERY tight continuation w that
//    brings the sum of g to BMOD, at least one option is complete after the strategy has read w.  This is checked
//    on the product of the m strategy runs; options are added one at a time from counterexamples.
// Every ring with b = BMOD mod 3 that contains a universal prefix (cut in front of it) is then sorted with
// waste at most e + CINIT.
//
// usage: lapcert2 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT LU outfile [PREF=3] [XL=4] [maxopt=12]
//                 [maxcfg=20000000] [onlyseed] [maxtuples=3000000] [verbose=0] [MINW=0] [ringfile] [repeat=1] [GK=5] [GL=14]
#include "lapn2_core.h"
#include <cstdint>
#include <deque>
typedef uint64_t u64;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static std::string show_tokens(const std::string &t) { std::string s; for (unsigned char ch : t) { char buf[16]; if (isbig(ch)) snprintf(buf, sizeof(buf), "R%d%c ", bcm(ch), (char)('a' + brank(ch))); else snprintf(buf, sizeof(buf), "%d ", (int)ch); s += buf; } return s; }
int main(int argc, char **argv) {
    if (argc < 12) { fprintf(stderr, "usage: lapcert2 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT LU outfile [PREF] [XL] [maxopt] [maxcfg] [onlyseed] [maxtuples] [verbose]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); MCAP = atoi(argv[5]);
    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]); int LU = atoi(argv[10]); const char *outfile = argv[11];
    int PREF = argc > 12 ? atoi(argv[12]) : 3; int XL = argc > 13 ? atoi(argv[13]) : 4; int maxopt = argc > 14 ? atoi(argv[14]) : 12;
    size_t maxcfg = argc > 15 ? (size_t)atoll(argv[15]) : 20000000;
    std::string onlyseed = (argc > 16 && strcmp(argv[16], "-") != 0) ? argv[16] : "";
    size_t maxtuples = argc > 17 ? (size_t)atoll(argv[17]) : 3000000; int verbose = argc > 18 ? atoi(argv[18]) : 0;
    int MINW = argc > 19 ? atoi(argv[19]) : 0;      // the ring has at least this many letters after the prefix
    std::string ringfile = (argc > 20 && strcmp(argv[20], "-") != 0) ? argv[20] : ""; int REP = argc > 21 ? atoi(argv[21]) : 1;
    int GK = argc > 22 ? atoi(argv[22]) : 5; int GL = argc > 23 ? atoi(argv[23]) : 14;      // limits of the start phase
    BUDG = 1; DUMPOK = 1; CLEAN = 0;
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
    { size_t cnt = 0; for (size_t x = 0; x < N; x++) cnt += __builtin_popcount(X[x]);
      printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d: configurations %zu, safe states %zu\n", BMOD, KMOV, LEFT, LMAX, MCAP, RSTR, SMAX, CMAX, CINIT, N, cnt); fflush(stdout);
      if (!cnt) return 0; }
    std::vector<int> mark(N, 0); int stamp = 0; std::vector<int> cl;
    auto closure = [&](int c) { cl.clear(); stamp++; cl.push_back(c); mark[c] = stamp;
        for (size_t i = 0; i < cl.size(); i++) { int x = cl[i]; for (int e = fhead[x]; e < fhead[x + 1]; e++) { int y = fedge[e]; if (mark[y] != stamp) { mark[y] = stamp; cl.push_back(y); } } } };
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
    // ---- the strategy: (configuration, h_prev, letter) -> configuration, fixed once asked for
    std::unordered_map<u64, int> strat; std::unordered_set<u64> used;
    auto answer = [&](int c, int h0, int letter) -> int {
        u64 k = ((u64)c * 4 + h0) * 6 + letter; auto it = strat.find(k); if (it != strat.end()) return it->second;
        int h = letter / 3 + 1; closure(c);
        int best = -1; bool bestused = false; long long bk = 0;
        for (int x : cl) { const int *a = &addt[((size_t)x * 6 + letter) * NJ]; for (int j = 0; j < NJ; j++) { int y = a[j]; if (y < 0 || !(X[y] & (1 << (h - 1)))) continue;
            bool u = used.count((u64)y * 4 + h) > 0; long long kk = key(y);
            if (best < 0 || (u && !bestused) || (u == bestused && kk < bk)) { best = y; bestused = u; bk = kk; } } }
        strat[k] = best; if (best >= 0) used.insert((u64)best * 4 + h);
        return best;
    };
    // ---- completion of (leftover, zeros, list) by internal moves
    struct Opt { std::string X; int z0; int c; };
    std::unordered_map<std::string, char> wmemo; long long wsearch = 0;
    auto complete = [&](const Opt &o, int s) -> bool {
        const Cfg &cs = cfgs[s]; int len = (int)cs.size() - 1; unsigned char lb = (unsigned char)cs[len];
        if (o.X.empty()) { std::vector<Cfg> stack; std::unordered_set<std::string> seen; stack.push_back(cs); seen.insert(cs);
            auto it = wmemo.find(cs); if (it != wmemo.end()) return it->second;
            bool ok = false; std::vector<Cfg> out;
            while (!stack.empty() && !ok && seen.size() < 200000) { Cfg c = stack.back(); stack.pop_back(); if (accepting(c)) { ok = true; break; } out.clear(); moves(c, out); for (auto &d : out) if (seen.insert(d).second) stack.push_back(d); }
            wmemo[cs] = ok; wsearch++; return ok; }
        int kb = 0; for (unsigned char t : o.X) if (isbig(t)) kb++;
        Cfg start = o.X; for (int i = 0; i < o.z0 + 3 * mof(lb); i++) start.push_back((char)0);
        for (int i = 0; i < len; i++) { unsigned char x = (unsigned char)cs[i]; if (isbig(x)) x = mkbig(bcm(x), brank(x) + kb); start.push_back((char)x); }
        start.push_back((char)mklast(0, pkof(lb), tzof(lb), crof(lb)));
        auto it = wmemo.find(start); if (it != wmemo.end()) return it->second;
        std::vector<Cfg> stack; std::unordered_set<std::string> seen; stack.push_back(start); seen.insert(start);
        bool ok = false; std::vector<Cfg> out;
        while (!stack.empty() && !ok && seen.size() < 200000) { Cfg c = stack.back(); stack.pop_back(); if (accepting(c)) { ok = true; break; } out.clear(); moves(c, out); for (auto &d : out) if (seen.insert(d).second) stack.push_back(d); }
        wmemo[start] = ok; wsearch++; return ok;
    };
    // ---- ring mode: rings from a file (tokens h;g in reading order); which cuts have a lap "start phase with a
    //      leftover, then the strategy, then completion with the leftover"?
    //      Start phase: the first letters (at most LU) with their own, larger limits (GK right-movers, GL tokens),
    //      jumps, stores and dumps but no drop.  Then a suffix of the list is frozen (zeros and right-movers whose
    //      targets are larger than those of the right-movers that stay); the rest must be a safe configuration.
    if (!ringfile.empty()) {
        FILE *fr = fopen(ringfile.c_str(), "r"); char line[8192]; long long nr = 0, okr = 0, printed = 0; std::vector<long long> hist(64, 0);
        std::unordered_map<std::string, std::vector<Opt> > optmemo;      // prefix word -> options
        size_t maxg = 0;
        while (fr && fgets(line, sizeof(line), fr)) {
            std::vector<int> base; for (char *p = line; *p; p++) if (*p == ';' && p > line && p[1]) base.push_back((p[-1] - 48 - 1) * 3 + (p[1] - 48));
            if (base.empty()) continue;
            int a = (int)base.size() * REP; std::vector<int> w(a); for (int i = 0; i < a; i++) w[i] = base[i % base.size()];
            int good = 0;
            for (int k0 = 0; k0 < a; k0++) {
                bool acc = false;
                for (int len = 1; len <= LU && len < a && !acc; len++) {
                    std::string pw; for (int i = 0; i < len; i++) pw.push_back((char)(48 + w[(k0 + i) % a]));
                    auto om = optmemo.find(pw);
                    if (om == optmemo.end()) {
                        // start phase over the letters of pw
                        int KM0 = KMOV, LM0 = LMAX; KMOV = GK; LMAX = GL;
                        std::unordered_set<std::string> level; { Cfg c; c.push_back((char)mklast(0, 0, 0, CINIT)); level.insert(c); }
                        for (int i = 0; i < len; i++) {
                            // closure without drops
                            std::vector<Cfg> stack(level.begin(), level.end()); std::vector<Cfg> out;
                            while (!stack.empty()) { Cfg c = stack.back(); stack.pop_back(); out.clear(); moves(c, out);
                                for (auto &d : out) { if (d.size() + 1 == c.size()) continue; if (level.insert(d).second) stack.push_back(d); } }
                            if (level.size() > maxg) maxg = level.size();
                            std::unordered_set<std::string> nx; int letter = pw[i] - 48;
                            for (auto &c : level) for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_letter(c, letter / 3 + 1, letter % 3, j, dd)) nx.insert(dd); }
                            level.swap(nx);
                        }
                        { std::vector<Cfg> stack(level.begin(), level.end()); std::vector<Cfg> out;
                          while (!stack.empty()) { Cfg c = stack.back(); stack.pop_back(); out.clear(); moves(c, out);
                              for (auto &d : out) { if (d.size() + 1 == c.size()) continue; if (level.insert(d).second) stack.push_back(d); } } }
                        KMOV = KM0; LMAX = LM0;
                        int lh = (pw.back() - 48) / 3 + 1;
                        std::vector<Opt> cand; std::unordered_set<std::string> seenopt;
                        for (auto &c : level) {
                            int L = (int)c.size() - 1; unsigned char lb = (unsigned char)c[L];
                            for (int k = 0; k <= XL && k < L; k++) {
                                std::string Xs = c.substr(L - k, k); bool ok = true; int minx = 99, ka = 0, maxa = -1;
                                for (unsigned char t : Xs) { if (!isbig(t) && t != 0) ok = false; if (isbig(t)) minx = std::min(minx, brank(t)); }
                                for (int i = 0; i < L - k; i++) { unsigned char t = (unsigned char)c[i]; if (isbig(t)) { ka++; maxa = std::max(maxa, brank(t)); } }
                                if (!ok || (minx < 99 && maxa >= minx)) continue;
                                if (k > 0 && minx == 99) continue;
                                for (auto &ch : Xs) { unsigned char t = (unsigned char)ch; if (isbig(t)) ch = (char)mkbig(bcm(t), brank(t) - ka); }
                                Cfg act = c.substr(0, L - k); act.push_back((char)mklast(mof(lb), pkof(lb), 0, crof(lb)));
                                auto it = id.find(act); if (it == id.end()) continue;
                                int ca = it->second; if (!(X[ca] & (1 << (lh - 1)))) continue;
                                Opt o; o.X = Xs; o.z0 = 0; o.c = ca; std::string k2 = Xs + "|" + std::to_string(ca);
                                if (seenopt.insert(k2).second) cand.push_back(o);
                            }
                        }
                        om = optmemo.emplace(pw, std::move(cand)).first;
                    }
                    int lh = (pw.back() - 48) / 3 + 1;
                    for (auto &o : om->second) {
                        int s = o.c, hh = lh;
                        for (int t = len; t < a; t++) { int l2 = w[(k0 + t) % a]; s = answer(s, hh, l2); hh = l2 / 3 + 1; if (s < 0) break; }
                        if (s >= 0 && complete(o, s)) { acc = true; break; }
                    }
                }
                if (acc) good++;
            }
            nr++; if (good) okr++; hist[std::min(good, 63)]++;
            if (!good && printed < 10) { printed++; printf("  no cut:"); for (int l : w) printf(" %d;%d", l / 3 + 1, l % 3); printf("\n"); }
        }
        if (fr) fclose(fr);
        printf("rings %lld (each line repeated %d times), with a lap (leftover, strategy, completion): %lld   (largest start phase %zu configurations)\n", nr, REP, okr, maxg);
        printf("  accepted cuts -> rings:"); for (int k = 0; k < 64; k++) if (hist[k]) printf(" %d:%lld", k, hist[k]); printf("\n");
        return 0;
    }
    // ---- prefixes
    FILE *fo = fopen(outfile, "w");
    struct Node { std::vector<int> w; std::vector<int> set; };
    std::vector<Node> cur; { Node n; n.set.push_back(0); cur.push_back(n); }
    std::vector<std::string> univ; long long tried = 0, nuniv = 0;
    auto has_univ_factor = [&](const std::string &w) { for (auto &u : univ) if (u.size() <= w.size() && w.find(u) != std::string::npos) return true; return false; };
    for (int len = 1; len <= LU; len++) {
        std::vector<Node> nxt; long long f0 = nuniv, t0 = tried;
        for (auto &nd : cur) {
            std::vector<int> clo; { stamp++; clo = nd.set; for (int x : clo) mark[x] = stamp; for (size_t i = 0; i < clo.size(); i++) { int x = clo[i]; for (int e = fhead[x]; e < fhead[x + 1]; e++) { int y = fedge[e]; if (mark[y] != stamp) { mark[y] = stamp; clo.push_back(y); } } } }
            for (int letter = 0; letter < 6; letter++) {
                if (!nd.w.empty() && !tightL(nd.w.back(), letter)) continue;
                std::string ws; for (int l : nd.w) ws.push_back((char)(48 + l)); ws.push_back((char)(48 + letter));
                if (has_univ_factor(ws)) continue;
                Node n2; n2.w = nd.w; n2.w.push_back(letter);
                stamp++;
                for (int x : clo) { const int *a = &addt[((size_t)x * 6 + letter) * NJ]; for (int j = 0; j < NJ; j++) if (a[j] >= 0 && mark[a[j]] != stamp) { mark[a[j]] = stamp; n2.set.push_back(a[j]); } }
                if (n2.set.empty()) continue;
                bool doit = onlyseed.empty() || onlyseed == ws;
                bool isuniv = false;
                if (doit) {
                    tried++;
                    int lh = letter / 3 + 1; int sg = 0; for (int l : n2.w) sg += l % 3; sg %= 3;
                    // options
                    std::vector<Opt> cand; std::unordered_set<std::string> seenopt;
                    for (int cf : n2.set) {
                        const Cfg &c = cfgs[cf]; int L = (int)c.size() - 1; unsigned char lb = (unsigned char)c[L];
                        if (X[cf] & (1 << (lh - 1))) { Opt o; o.X = ""; o.z0 = 0; o.c = cf; std::string k2 = "|" + std::to_string(cf); if (seenopt.insert(k2).second) cand.push_back(o); }
                        if (pkof(lb)) continue;
                        for (int k = 1; k <= XL && k < L; k++) {
                            std::string Xs = c.substr(L - k, k); bool ok = true; int minx = 99, ka = 0, maxa = -1;
                            for (unsigned char t : Xs) { if (!isbig(t) && t != 0) ok = false; if (isbig(t)) minx = std::min(minx, brank(t)); }
                            for (int i = 0; i < L - k; i++) { unsigned char t = (unsigned char)c[i]; if (isbig(t)) { ka++; maxa = std::max(maxa, brank(t)); } }
                            if (!ok || (minx < 99 && maxa >= minx)) continue;
                            bool hasbig = minx < 99; if (!hasbig) continue;                 // a leftover of zeros only is the same as dropping them
                            for (auto &ch : Xs) { unsigned char t = (unsigned char)ch; if (isbig(t)) ch = (char)mkbig(bcm(t), brank(t) - ka); }
                            Cfg act = c.substr(0, L - k); act.push_back((char)mklast(mof(lb), 0, 0, crof(lb)));
                            auto it = id.find(act); if (it == id.end()) continue;
                            int ca = it->second; if (!(X[ca] & (1 << (lh - 1)))) continue;
                            Opt o; o.X = Xs; o.z0 = tzof(lb); o.c = ca; std::string k2 = Xs + "|" + std::to_string(o.z0) + "|" + std::to_string(ca);
                            if (seenopt.insert(k2).second) cand.push_back(o);
                        }
                    }
                    if (!cand.empty()) {
                        // product check, options added from counterexamples
                        std::vector<int> chosen; std::string failword; bool fail = false; size_t tuples = 0;
                        while (true) {
                            // breadth first over tuples
                            struct T { std::vector<int> s; int lh, gr, parent, letter, depth; };
                            std::vector<T> ts; std::unordered_set<std::string> seen; std::deque<int> q;
                            auto tkey = [&](const std::vector<int> &s, int lhh, int gr) { std::string k((const char *)s.data(), s.size() * sizeof(int)); k.push_back((char)lhh); k.push_back((char)gr); return k; };
                            { T t; for (int oi : chosen) t.s.push_back(cand[oi].c); t.lh = lh; t.gr = sg; t.parent = -1; t.letter = -1; t.depth = 0; ts.push_back(t); seen.insert(tkey(t.s, lh, sg)); q.push_back(0); }
                            int bad = -1; bool over = false;
                            while (!q.empty() && bad < 0) {
                                int v = q.front(); q.pop_front();
                                // may the ring end here?
                                if (ts[v].gr == BMOD && ts[v].depth >= MINW) { bool okk = false; for (size_t i = 0; i < chosen.size() && !okk; i++) if (complete(cand[chosen[i]], ts[v].s[i])) okk = true; if (!okk) { bad = v; break; } }
                                for (int l2 = 0; l2 < 6; l2++) { int h = l2 / 3 + 1, g = l2 % 3; if (!(g <= ts[v].lh && ts[v].lh <= g + h)) continue;
                                    T t; t.lh = h; t.gr = (ts[v].gr + g) % 3; t.parent = v; t.letter = l2; t.depth = std::min(ts[v].depth + 1, MINW);
                                    for (int sc : ts[v].s) t.s.push_back(answer(sc, ts[v].lh, l2));
                                    std::string k = tkey(t.s, t.lh, t.gr); k.push_back((char)t.depth); if (!seen.insert(k).second) continue;
                                    ts.push_back(t); q.push_back((int)ts.size() - 1);
                                    if (ts.size() > maxtuples) { over = true; break; } }
                                if (over) break;
                            }
                            tuples = ts.size();
                            if (over) { fail = true; failword = "(too many tuples)"; break; }
                            if (bad < 0) break;                                   // closed: universal
                            // the word of the counterexample
                            std::vector<int> wv; for (int v = bad; ts[v].parent >= 0; v = ts[v].parent) wv.push_back(ts[v].letter); std::reverse(wv.begin(), wv.end());
                            int add = -1;
                            for (size_t oi = 0; oi < cand.size() && add < 0; oi++) { if (std::find(chosen.begin(), chosen.end(), (int)oi) != chosen.end()) continue;
                                int s = cand[oi].c, hh = lh; for (int l2 : wv) { s = answer(s, hh, l2); hh = l2 / 3 + 1; }
                                if (complete(cand[oi], s)) add = (int)oi; }
                            if (add < 0 || (int)chosen.size() >= maxopt) { fail = true; for (int l2 : wv) failword.push_back((char)(48 + l2)); if (add >= 0) failword += " (option limit)"; break; }
                            chosen.push_back(add);
                        }
                        if (!fail) {
                            isuniv = true; nuniv++; univ.push_back(ws); fprintf(fo, "%s 0\n", ws.c_str()); fflush(fo);
                            printf("  prefix %s: UNIVERSAL with %zu options (of %zu), %zu tuples\n", ws.c_str(), chosen.size(), cand.size(), tuples);
                            if (verbose) for (int oi : chosen) printf("      leftover [%s] zeros %d, rest: %s\n", show_tokens(cand[oi].X).c_str(), cand[oi].z0, show_tokens(cfgs[cand[oi].c].substr(0, cfgs[cand[oi].c].size() - 1)).c_str());
                            fflush(stdout);
                        } else if (verbose || !onlyseed.empty()) { printf("  prefix %s: not shown universal: options %zu, chosen %zu, counterexample %s\n", ws.c_str(), cand.size(), chosen.size(), failword.c_str()); fflush(stdout); }
                    }
                }
                if (!isuniv) nxt.push_back(std::move(n2));
            }
        }
        printf("prefixes of length %d: tried %lld, universal %lld, still open %zu (strategy answers %zu, completion searches %lld)\n", len, tried - t0, nuniv - f0, nxt.size(), strat.size(), wsearch); fflush(stdout);
        cur.swap(nxt);
        if (cur.empty()) break;
    }
    fclose(fo);
    printf("universal prefixes: %lld\n", nuniv);
    return 0;
}
