// Universal seams for the exact-code lap, by a subset construction that only keeps SAFE configurations.
//
// Model: lapg_core.h (exact codes, right and left jumps, store, dump, credit counter).
// Step 1  all configurations reachable from the empty list.
// Step 2  the safe set: the largest set X of states (configuration, h_prev, sum of g mod 3) from which every
//         tight letter has an answer (internal moves, then ADD) that lands in X again.  A state outside X loses
//         against some continuation, so for long rings only safe states matter.
// Step 3  for every prefix sigma (up to LU letters) the set S_sigma of configurations after sigma (all runs), and
//         T_sigma = its safe part.  From there on, subsets of safe configurations are followed letter by letter
//         (a deterministic automaton; with domination pruning).
// Step 4  for every ending u (up to LS letters): R_u = configurations from which the letters of u can be read so
//         that the lap is complete (all codes divisible by 3, a packet).  A subset state is bad for u if u could
//         be the end of the ring there (tight, sum of g = BMOD) and no member is in R_u.
//         (u | sigma) is a universal seam if no state reachable from T_sigma is bad for u.
// Every run counted here is a run of the model, so a ring that contains a universal seam (cut there) is sorted
// with waste at most e + CINIT.
//
// usage: lapgame4 BMOD KMOV LEFT LMAX OMAX MCAP RSTR SMAX CMAX CINIT LS LU outfile [maxcfg=14000000]
//                 [maxstates=4000000] [DUMP=1] [OMIN=-8] [DOM=1] [dumpfile] [LUX=LU] [ROUNDS=0]
#include "lapg_core.h"
#include <cstdint>
typedef uint64_t u64;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
int main(int argc, char **argv) {
    if (argc < 14) { fprintf(stderr, "usage: lapgame4 BMOD KMOV LEFT LMAX OMAX MCAP RSTR SMAX CMAX CINIT LS LU outfile [maxcfg] [maxstates] [DUMP] [OMIN] [DOM] [dumpfile]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); OMAX = atoi(argv[5]); MCAP = atoi(argv[6]);
    RSTR = atoi(argv[7]); SMAX = atoi(argv[8]); CMAX = atoi(argv[9]); int CINIT = atoi(argv[10]); int LS = atoi(argv[11]); int LU = atoi(argv[12]);
    const char *outfile = argv[13];
    size_t maxcfg = argc > 14 ? (size_t)atoll(argv[14]) : 14000000;
    size_t maxstates = argc > 15 ? (size_t)atoll(argv[15]) : 4000000;
    DUMPOK = argc > 16 ? atoi(argv[16]) : 1;
    OMIN = argc > 17 ? atoi(argv[17]) : -8;
    int DOM = argc > 18 ? atoi(argv[18]) : 1;
    const char *dumpfile = (argc > 19 && strcmp(argv[19], "-") != 0) ? argv[19] : nullptr;
    int ROUNDS = argc > 21 ? atoi(argv[21]) : 0;     // 0: the safe set (fixed point); N > 0: stop after N rounds (states that survive any N letters)
    int LUX = argc > 20 ? atoi(argv[20]) : LU;      // prefixes longer than LU (up to LUX) follow the automaton from the state at length LU
    BUDG = 1;
    // ---- step 1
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
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d OMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d DUMP=%d: configurations %zu, internal moves %zu\n",
           BMOD, KMOV, LEFT, LMAX, OMAX, MCAP, RSTR, SMAX, CMAX, CINIT, DUMPOK, N, E); fflush(stdout);
    std::vector<int> stq; stq.reserve(N);
    auto pre_star = [&](std::vector<char> &P) {
        stq.clear(); for (size_t x = 0; x < N; x++) if (P[x]) stq.push_back((int)x);
        while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!P[y]) { P[y] = 1; stq.push_back(y); } } }
    };
    auto pre_letter = [&](int letter, const std::vector<char> &S, std::vector<char> &P) {
        for (size_t x = 0; x < N; x++) { char ok = 0; const int *a = &addt[(x * 6 + letter) * NJ]; for (int j = 0; j < NJ && !ok; j++) if (a[j] >= 0 && S[a[j]]) ok = 1; P[x] = ok; }
        pre_star(P);
    };
    std::vector<char> accs(N, 0); for (size_t x = 0; x < N; x++) accs[x] = accepting(cfgs[x]) ? 1 : 0;
    pre_star(accs);
    auto layer = [&](int lh, int gr) { return (lh - 1) * 3 + gr; };
    // ---- step 2: the safe set
    std::vector<unsigned char> X(N, 63);
    {
        std::vector<char> P(N), S(N); bool changed = true; int iter = 0;
        while (changed) {
            if (ROUNDS > 0 && iter >= ROUNDS) break;
            changed = false; iter++;
            std::vector<unsigned char> NX = X;
            for (int letter = 0; letter < 6; letter++) {
                int h = letter / 3 + 1, g = letter % 3;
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
            for (size_t x = 0; x < N; x++) if (NX[x] != X[x]) { changed = true; break; }
            X.swap(NX);
        }
        size_t cnt = 0; for (size_t x = 0; x < N; x++) cnt += __builtin_popcount(X[x]);
        printf("safe states: %zu (of %zu), %d rounds\n", cnt, 6 * N, iter); fflush(stdout);
        if (!cnt) return 0;
    }
    // ---- domination data
    std::vector<int> cfg_rest(N); std::vector<unsigned char> cfg_cr(N), cfg_pr(N), cfg_z(N);
    { std::unordered_map<std::string, int> rest_id;
      for (size_t x = 0; x < N; x++) { const Cfg &c = cfgs[x]; unsigned char lb = (unsigned char)c[c.size() - 1]; std::string r = c.substr(0, c.size() - 1); int z = 0;
          while (!r.empty() && r[r.size() - 1] == 0) { r.pop_back(); z++; }
          r.push_back((char)mof(lb));
          auto it2 = rest_id.find(r); int rid; if (it2 == rest_id.end()) { rid = (int)rest_id.size(); rest_id[r] = rid; } else rid = it2->second;
          int tot = pkof(lb) ? 200 : tzof(lb) + z;
          cfg_rest[x] = rid; cfg_cr[x] = (unsigned char)crof(lb); cfg_pr[x] = (unsigned char)tot; cfg_z[x] = (unsigned char)z; } }
    auto prune = [&](std::vector<int> &v) {
        if (!DOM || v.size() < 2) return;
        std::sort(v.begin(), v.end(), [&](int a, int b) { if (cfg_rest[a] != cfg_rest[b]) return cfg_rest[a] < cfg_rest[b]; if (cfg_cr[a] != cfg_cr[b]) return cfg_cr[a] > cfg_cr[b]; if (cfg_z[a] != cfg_z[b]) return cfg_z[a] > cfg_z[b]; return cfg_pr[a] > cfg_pr[b]; });
        std::vector<int> out; size_t i = 0;
        while (i < v.size()) {
            size_t j = i; size_t first = out.size();
            while (j < v.size() && cfg_rest[v[j]] == cfg_rest[v[i]]) {
                int x = v[j]; bool dom = false;
                for (size_t k = first; k < out.size() && !dom; k++) { int y = out[k]; if (cfg_cr[y] >= cfg_cr[x] && cfg_z[y] >= cfg_z[x] && cfg_pr[y] >= cfg_pr[x]) dom = true; }
                if (!dom) out.push_back(x);
                j++;
            }
            i = j;
        }
        v.swap(out);
    };
    // ---- successors of a configuration under a letter (all runs), memoised
    std::unordered_map<u64, std::vector<int> > succ_memo;
    std::vector<int> mark(N, 0); int stamp = 0;
    auto succ = [&](int c, int letter) -> const std::vector<int> & {
        u64 key = (u64)c * 6 + letter; auto it = succ_memo.find(key); if (it != succ_memo.end()) return it->second;
        std::vector<int> cl; stamp++; cl.push_back(c); mark[c] = stamp;
        for (size_t i = 0; i < cl.size(); i++) { int x = cl[i]; for (int e = fhead[x]; e < fhead[x + 1]; e++) { int y = fedge[e]; if (mark[y] != stamp) { mark[y] = stamp; cl.push_back(y); } } }
        std::vector<int> out;
        for (int x : cl) { const int *a = &addt[((size_t)x * 6 + letter) * NJ]; for (int j = 0; j < NJ; j++) if (a[j] >= 0) out.push_back(a[j]); }
        std::sort(out.begin(), out.end()); out.erase(std::unique(out.begin(), out.end()), out.end());
        return succ_memo.emplace(key, std::move(out)).first->second;
    };
    // ---- subsets and automaton states
    std::unordered_multimap<u64, int> subset_id; std::vector<std::vector<int> > subsets;
    auto get_subset = [&](std::vector<int> &v) {
        u64 hsh = 1469598103934665603ULL; for (int x : v) { hsh ^= (u64)(unsigned)x; hsh *= 1099511628211ULL; hsh ^= hsh >> 31; }
        auto rg = subset_id.equal_range(hsh);
        for (auto it = rg.first; it != rg.second; ++it) if (subsets[it->second] == v) return it->second;
        int k = (int)subsets.size(); subset_id.insert(std::make_pair(hsh, k)); subsets.push_back(v); subsets.back().shrink_to_fit();
        return k;
    };
    struct D { int sub, lasth, gr; };
    std::vector<D> ds; std::unordered_map<u64, int> dmap; std::vector<int> trans;
    auto get_state = [&](int sub, int lasth, int gr) {
        u64 k = ((u64)sub * 3 + lasth) * 3 + gr; auto it = dmap.find(k); if (it != dmap.end()) return it->second;
        int q = (int)ds.size(); dmap[k] = q; ds.push_back({sub, lasth, gr}); return q;
    };
    // ---- step 3: prefixes
    struct Pref { std::string w; int q; };
    std::vector<Pref> prefs;
    {
        struct Node { std::vector<int> w; std::vector<int> set; };
        std::vector<Node> cur; { Node n; n.set.push_back(0); cur.push_back(n); }
        for (int len = 1; len <= LU; len++) {
            std::vector<Node> nxt; size_t nsafe = 0, maxset = 0;
            for (auto &nd : cur) {
                for (int letter = 0; letter < 6; letter++) {
                    if (!nd.w.empty() && !tightL(nd.w.back(), letter)) continue;
                    Node n2; n2.w = nd.w; n2.w.push_back(letter);
                    for (int x : nd.set) { const std::vector<int> &sc = succ(x, letter); n2.set.insert(n2.set.end(), sc.begin(), sc.end()); }
                    std::sort(n2.set.begin(), n2.set.end()); n2.set.erase(std::unique(n2.set.begin(), n2.set.end()), n2.set.end());
                    if (n2.set.empty()) continue;
                    if (n2.set.size() > maxset) maxset = n2.set.size();
                    int sg = 0; for (int l : n2.w) sg += l % 3;
                    int lh = letter / 3 + 1, gr = sg % 3; unsigned char bit = (unsigned char)(1 << layer(lh, gr));
                    std::vector<int> safe; for (int x : n2.set) if (X[x] & bit) safe.push_back(x);
                    if (!safe.empty()) { prune(safe); std::sort(safe.begin(), safe.end()); int sub = get_subset(safe); int q = get_state(sub, lh, gr);
                        std::string ws; for (int l : n2.w) ws.push_back((char)(48 + l)); prefs.push_back({ws, q}); nsafe++; }
                    nxt.push_back(std::move(n2));
                }
            }
            printf("prefixes of length %d: %zu words, with a safe state %zu, largest set %zu\n", len, nxt.size(), nsafe, maxset); fflush(stdout);
            cur.swap(nxt);
        }
    }
    // ---- the automaton on safe subsets
    size_t maxsub = 0; unsigned long long sumsub = 0; bool capped = false;
    for (size_t head = 0; head < ds.size(); head++) {
        if (ds.size() > maxstates) { capped = true; break; }
        D d = ds[head];
        if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
        std::vector<int> st = subsets[d.sub];
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3;
            if (!(g <= d.lasth && d.lasth <= g + h)) continue;
            int gr2 = (d.gr + g) % 3; unsigned char bit = (unsigned char)(1 << layer(h, gr2));
            std::vector<int> ns;
            for (int x : st) { const std::vector<int> &sc = succ(x, letter); for (int y : sc) if (X[y] & bit) ns.push_back(y); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            prune(ns); std::sort(ns.begin(), ns.end());
            if (ns.size() > maxsub) maxsub = ns.size();
            size_t before = subsets.size(); int sub = get_subset(ns); if (subsets.size() > before) sumsub += ns.size();
            int t = get_state(sub, h, gr2);
            if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
            trans[head * 6 + letter] = t;
        }
        if ((head & 0x3FFF) == 0x3FFF) { fprintf(stderr, "  states %zu / %zu, subset entries %llu, memo %zu\n", head, ds.size(), sumsub, succ_memo.size()); }
    }
    size_t nd = ds.size(); trans.resize(nd * 6, -1);
    printf("automaton on safe subsets: states %zu%s, largest subset %zu, subset entries %llu\n", nd, capped ? " (CAPPED)" : "", maxsub, sumsub); fflush(stdout);
    if (capped) return 2;
    // dump for gscan: header, transitions, prefixes of length LU, then one record per ending word
    FILE *fdump = nullptr;
    if (dumpfile) {
        fdump = fopen(dumpfile, "wb");
        int np = 0; for (auto &pf : prefs) if ((int)pf.w.size() == LU) np++;
        int hdr[6] = {0x47534332, (int)nd, LU, np, LS, BMOD}; fwrite(hdr, sizeof(int), 6, fdump);
        fwrite(trans.data(), sizeof(int), nd * 6, fdump);
        { std::vector<int> info(nd * 3); for (size_t x = 0; x < nd; x++) { info[x * 3] = ds[x].sub; info[x * 3 + 1] = ds[x].lasth; info[x * 3 + 2] = ds[x].gr; } fwrite(info.data(), sizeof(int), nd * 3, fdump); }
        for (auto &pf : prefs) if ((int)pf.w.size() == LU) { fwrite(pf.w.data(), 1, LU, fdump); fwrite(&pf.q, sizeof(int), 1, fdump); }
    }
    auto dump_fin = [&](const std::vector<int> &word, const std::vector<char> &RR) {
        if (!fdump) return;
        std::vector<unsigned char> bits((nd + 7) / 8, 0);
        for (size_t q = 0; q < nd; q++) { bool fin = false; for (int x : subsets[ds[q].sub]) if (RR[x]) { fin = true; break; } if (fin) bits[q >> 3] |= (unsigned char)(1 << (q & 7)); }
        int len = (int)word.size(); fwrite(&len, sizeof(int), 1, fdump); for (int l : word) { unsigned char ch = (unsigned char)l; fwrite(&ch, 1, 1, fdump); }
        fwrite(bits.data(), 1, bits.size(), fdump);
    };
    // ---- longer prefixes: follow the automaton
    { size_t i0 = 0; std::vector<Pref> ext;
      for (auto &pf : prefs) if ((int)pf.w.size() == LU) ext.push_back(pf);
      for (int len = LU + 1; len <= LUX; len++) { std::vector<Pref> nx;
          for (auto &pf : ext) for (int letter = 0; letter < 6; letter++) { if (!tightL(pf.w.back() - 48, letter)) continue; int t = trans[(size_t)pf.q * 6 + letter]; if (t < 0) continue; Pref p2; p2.w = pf.w; p2.w.push_back((char)(48 + letter)); p2.q = t; nx.push_back(p2); }
          for (auto &p2 : nx) prefs.push_back(p2);
          printf("prefixes of length %d (through the automaton): %zu\n", len, nx.size()); fflush(stdout);
          ext.swap(nx); }
      (void)i0; }
    std::sort(prefs.begin(), prefs.end(), [](const Pref &a, const Pref &b) { if (a.w.size() != b.w.size()) return a.w.size() < b.w.size(); return a.w < b.w; });
    // ---- step 4: endings and seams
    std::vector<int> rh(nd + 1, 0), re;
    { for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) rh[y + 1]++; }
      for (size_t x = 0; x < nd; x++) rh[x + 1] += rh[x];
      re.resize(rh[nd]); std::vector<int> fp(rh.begin(), rh.end() - 1);
      for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) re[fp[y]++] = (int)x; } }
    struct Seam { std::string w; int ls; };
    std::vector<Seam> seams;
    std::vector<char> R(N), R2(N), cobad(nd); std::vector<int> sq;
    long long nend = 0;
    { std::vector<int> emptyw; dump_fin(emptyw, accs); }
    for (int KL = 1; KL <= LS; KL++) {
        std::vector<int> word(KL, 0); long long found_len = 0, words_len = 0;
        while (true) {
            bool okw = true; for (int i = 0; i + 1 < KL && okw; i++) if (!tightL(word[i], word[i + 1])) okw = false;
            if (okw) {
                R = accs;
                for (int i = KL - 1; i >= 0; i--) { pre_letter(word[i], R, R2); R.swap(R2); }
                dump_fin(word, R);
                int sg = 0; for (int i = 0; i < KL; i++) sg += word[i] % 3;
                int h1 = word[0] / 3 + 1, g1 = word[0] % 3; int grneed = (((BMOD - sg) % 3) + 3) % 3;
                std::fill(cobad.begin(), cobad.end(), 0); sq.clear();
                for (size_t q = 0; q < nd; q++) {
                    if (ds[q].gr != grneed) continue;
                    if (!(g1 <= ds[q].lasth && ds[q].lasth <= g1 + h1)) continue;
                    bool fin = false; for (int x : subsets[ds[q].sub]) if (R[x]) { fin = true; break; }
                    if (!fin) { cobad[q] = 1; sq.push_back((int)q); }
                }
                while (!sq.empty()) { int x = sq.back(); sq.pop_back(); for (int e = rh[x]; e < rh[x + 1]; e++) { int y = re[e]; if (!cobad[y]) { cobad[y] = 1; sq.push_back(y); } } }
                std::string us; for (int l : word) us.push_back((char)(48 + l));
                long long cnt = 0; std::unordered_set<std::string> got;
                for (auto &pf : prefs) { if (cobad[pf.q]) continue; if (!tightL(word[KL - 1], pf.w[0] - 48)) continue;
                    bool has = false; for (size_t l = 1; l < pf.w.size() && !has; l++) if (got.count(pf.w.substr(0, l))) has = true;
                    if (has) continue;
                    got.insert(pf.w); seams.push_back({us + pf.w, KL}); cnt++; }
                found_len += cnt; words_len++; nend++;
            }
            int i = KL - 1; while (i >= 0 && word[i] == 5) { word[i] = 0; i--; }
            if (i < 0) break;
            word[i]++;
        }
        printf("endings of length %d: %lld words, seams found %lld\n", KL, words_len, found_len); fflush(stdout);
    }
    if (fdump) fclose(fdump);
    // keep the seams that contain no shorter seam as a factor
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
