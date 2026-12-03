// The lap restricted to a learned set Y of boundary configurations: subset construction, dead words, seams.
//
// Model: lapn_core.h.  Y (from laplearn) holds configurations just after an ADD.  A run is "within Y" if, after
// the first LU letters, each of its boundary configurations is in Y; the internal moves between letters are free.
//   start     for every tight word sigma of LU letters: all runs from the empty list, then the part in Y
//   automaton sets of configurations of Y, followed letter by letter (dominated configurations dropped)
//   dead      a set with no configuration: the word has no run within Y
//   endings   for u of at most LS letters: fin_u(c) = from c the letters of u can be read (any configurations)
//             so that the lap can be completed.  A set is bad for u if u may be the end of the ring there (tight,
//             sum of g) and no member has fin_u.
//   seam      (u | sigma) is universal if no set reachable from the start set of sigma is dead or bad for u.
// Output: the seams (for avoid.exe), and the shortest words that lead from a start set to the dead set (to make
// Y larger with laplearn).
//
// usage: lapydfa BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT Yfile LU LS outfile deadfile [maxstates=3000000]
#include "lapn_core.h"
#include <cstdint>
#include <deque>
typedef uint64_t u64;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static std::unordered_map<std::string, int> cfg_id; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > jsucc; static std::vector<char> jdone, accm; static std::vector<int> yid;
static std::unordered_map<std::string, int> rest_id; static std::vector<int> c_rest; static std::vector<unsigned char> c_cr, c_pr, c_z;
static int get_id(const Cfg &c) {
    auto it = cfg_id.find(c); if (it != cfg_id.end()) return it->second;
    int id = (int)cfgs.size(); cfg_id[c] = id; cfgs.push_back(c); jsucc.emplace_back(); jdone.push_back(0); accm.push_back(0); yid.push_back(-1);
    unsigned char lb = (unsigned char)c[c.size() - 1]; std::string r = c.substr(0, c.size() - 1); int z = 0;
    while (!r.empty() && r[r.size() - 1] == 0) { r.pop_back(); z++; }
    r.push_back((char)mof(lb));
    auto it2 = rest_id.find(r); int rid; if (it2 == rest_id.end()) { rid = (int)rest_id.size(); rest_id[r] = rid; } else rid = it2->second;
    c_rest.push_back(rid); c_cr.push_back((unsigned char)crof(lb)); c_pr.push_back((unsigned char)(pkof(lb) ? 200 : tzof(lb) + z)); c_z.push_back((unsigned char)z);
    return id;
}
static void ensure(int x) {
    if (jdone[x]) return; jdone[x] = 1;
    std::vector<Cfg> out; Cfg cx = cfgs[x]; moves(cx, out);
    std::vector<int> js; for (auto &d : out) js.push_back(get_id(d));
    std::sort(js.begin(), js.end()); js.erase(std::unique(js.begin(), js.end()), js.end());
    jsucc[x] = js;
}
static std::vector<int> markv; static int stampv = 0;
static void closure(const std::vector<int> &T, std::vector<int> &cl) {
    cl = T; stampv++;
    if (markv.size() < cfgs.size() + 16) markv.resize(cfgs.size() * 2 + 1024, 0);
    for (int x : cl) markv[x] = stampv;
    for (size_t i = 0; i < cl.size(); i++) { int x = cl[i]; ensure(x); if (markv.size() < cfgs.size() + 16) markv.resize(cfgs.size() * 2 + 1024, 0);
        for (int y : jsucc[x]) if (markv[y] != stampv) { markv[y] = stampv; cl.push_back(y); } }
}
static bool completable(int x) {
    if (accm[x]) return accm[x] == 1;
    std::vector<int> one(1, x), cl; closure(one, cl);
    bool ok = false; for (int y : cl) if (accepting(cfgs[y])) { ok = true; break; }
    accm[x] = ok ? 1 : 2; return ok;
}
static void step(const std::vector<int> &S, int letter, std::vector<int> &nx) {
    std::vector<int> cl; closure(S, cl); nx.clear();
    for (int x : cl) for (int j = 0; j <= MCAP; j++) { Cfg dd; Cfg cx = cfgs[x]; if (add_letter(cx, letter / 3 + 1, letter % 3, j, dd)) nx.push_back(get_id(dd)); }
    std::sort(nx.begin(), nx.end()); nx.erase(std::unique(nx.begin(), nx.end()), nx.end());
}
static void prune(std::vector<int> &v) {
    if (v.size() < 2) return;
    std::sort(v.begin(), v.end(), [](int a, int b) { if (c_rest[a] != c_rest[b]) return c_rest[a] < c_rest[b]; if (c_cr[a] != c_cr[b]) return c_cr[a] > c_cr[b]; if (c_z[a] != c_z[b]) return c_z[a] > c_z[b]; return c_pr[a] > c_pr[b]; });
    std::vector<int> out; size_t i = 0;
    while (i < v.size()) { size_t j = i; size_t first = out.size();
        while (j < v.size() && c_rest[v[j]] == c_rest[v[i]]) { int x = v[j]; bool dom = false;
            for (size_t k = first; k < out.size() && !dom; k++) { int y = out[k]; if (c_cr[y] >= c_cr[x] && c_z[y] >= c_z[x] && c_pr[y] >= c_pr[x]) dom = true; }
            if (!dom) out.push_back(x); j++; }
        i = j; }
    v.swap(out);
}
int main(int argc, char **argv) {
    if (argc < 15) { fprintf(stderr, "usage: lapydfa BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT Yfile LU LS outfile deadfile [maxstates]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); MCAP = atoi(argv[5]);
    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]);
    const char *yfile = argv[10]; int LU = atoi(argv[11]); int LS = atoi(argv[12]); const char *outfile = argv[13]; const char *deadfile = argv[14];
    size_t maxstates = argc > 15 ? (size_t)atoll(argv[15]) : 3000000;
    BUDG = 1; DUMPOK = 1;
    int c0; { Cfg c; c.push_back((char)mklast(0, 0, 0, CINIT)); c0 = get_id(c); }
    // Y
    std::vector<int> Y;
    { FILE *fy = fopen(yfile, "r"); char line[256];
      while (fy && fgets(line, sizeof(line), fy)) { Cfg c; for (char *p = line; p[0] && p[1] && p[0] != '\n'; p += 2) { unsigned v; sscanf(p, "%2x", &v); c.push_back((char)v); }
          if (c.empty()) continue; int x = get_id(c); if (yid[x] < 0) { yid[x] = (int)Y.size(); Y.push_back(x); } }
      if (fy) fclose(fy); }
    size_t NY = Y.size();
    // transitions inside Y
    std::vector<std::vector<int> > ysucc(NY * 6);
    { std::vector<int> one(1), nx;
      for (size_t i = 0; i < NY; i++) for (int l = 0; l < 6; l++) { one[0] = Y[i]; step(one, l, nx); for (int x : nx) if (yid[x] >= 0) ysucc[i * 6 + l].push_back(x); } }
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d: Y has %zu configurations (configurations met %zu)\n", BMOD, KMOV, LEFT, LMAX, MCAP, RSTR, SMAX, CMAX, CINIT, NY, cfgs.size()); fflush(stdout);
    // subsets (vectors of configuration ids, pruned and sorted) and states (subset, lasth, gres)
    std::unordered_multimap<u64, int> subset_id; std::vector<std::vector<int> > subsets;
    auto get_subset = [&](std::vector<int> &v) {
        u64 hsh = 1469598103934665603ULL; for (int x : v) { hsh ^= (u64)(unsigned)x; hsh *= 1099511628211ULL; hsh ^= hsh >> 31; }
        auto rg = subset_id.equal_range(hsh);
        for (auto it = rg.first; it != rg.second; ++it) if (subsets[it->second] == v) return it->second;
        int k = (int)subsets.size(); subset_id.insert(std::make_pair(hsh, k)); subsets.push_back(v); return k;
    };
    struct D { int sub, lasth, gr, parent, letter; };
    std::vector<D> ds; std::unordered_map<u64, int> dmap; std::vector<int> trans;
    auto get_state = [&](int sub, int lasth, int gr, int parent, int letter) {
        u64 k = ((u64)sub * 3 + lasth) * 3 + gr; auto it = dmap.find(k); if (it != dmap.end()) return it->second;
        int q = (int)ds.size(); dmap[k] = q; ds.push_back({sub, lasth, gr, parent, letter}); return q;
    };
    // start sets
    struct Pref { std::string w; int q; };
    std::vector<Pref> prefs; size_t nostart = 0;
    {
        struct Node { std::vector<int> w; std::vector<int> set; };
        std::vector<Node> cur; { Node n; n.set.push_back(c0); cur.push_back(n); }
        for (int len = 1; len <= LU; len++) {
            std::vector<Node> nxt;
            for (auto &nd : cur) for (int letter = 0; letter < 6; letter++) {
                if (!nd.w.empty() && !tightL(nd.w.back(), letter)) continue;
                Node n2; n2.w = nd.w; n2.w.push_back(letter); step(nd.set, letter, n2.set);
                if (n2.set.empty()) continue;
                nxt.push_back(std::move(n2));
            }
            cur.swap(nxt);
        }
        for (auto &nd : cur) {
            std::vector<int> t; for (int x : nd.set) if (yid[x] >= 0) t.push_back(x);
            prune(t); std::sort(t.begin(), t.end());
            std::string ws; int sg = 0; for (int l : nd.w) { ws.push_back((char)(48 + l)); sg += l % 3; }
            if (t.empty()) { nostart++; continue; }
            int sub = get_subset(t); int q = get_state(sub, nd.w.back() / 3 + 1, sg % 3, -1, -1); prefs.push_back({ws, q});
        }
        printf("prefixes of %d letters: %zu with a start set in Y, %zu without\n", LU, prefs.size(), nostart); fflush(stdout);
    }
    // the automaton
    size_t maxsub = 0; int deadstate = -1; bool capped = false;
    for (size_t head = 0; head < ds.size(); head++) {
        if (ds.size() > maxstates) { capped = true; break; }
        D d = ds[head];
        if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
        const std::vector<int> st = subsets[d.sub];
        if (st.empty()) continue;
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3;
            if (!(g <= d.lasth && d.lasth <= g + h)) continue;
            std::vector<int> ns;
            for (int x : st) { const std::vector<int> &sc = ysucc[(size_t)yid[x] * 6 + letter]; ns.insert(ns.end(), sc.begin(), sc.end()); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            prune(ns); std::sort(ns.begin(), ns.end());
            if (ns.size() > maxsub) maxsub = ns.size();
            int sub = get_subset(ns); int t = get_state(sub, h, (d.gr + g) % 3, (int)head, letter);
            if (ns.empty() && deadstate < 0) deadstate = t;
            if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
            trans[head * 6 + letter] = t;
        }
    }
    size_t nd = ds.size(); trans.resize(nd * 6, -1);
    size_t ndead = 0; for (size_t q = 0; q < nd; q++) if (subsets[ds[q].sub].empty()) ndead++;
    printf("automaton on subsets of Y: states %zu%s, largest subset %zu, dead states (no run within Y) %zu\n", nd, capped ? " (CAPPED)" : "", maxsub, ndead); fflush(stdout);
    if (capped) return 2;
    // shortest dead words: breadth first order of creation gives shortest words from some start
    { FILE *fd = fopen(deadfile, "w"); long long nw = 0;
      for (size_t q = 0; q < nd && nw < 2000; q++) if (subsets[ds[q].sub].empty()) {
          std::string w; int x = (int)q; while (x >= 0 && ds[x].letter >= 0) { w.push_back((char)(48 + ds[x].letter)); x = ds[x].parent; }
          std::reverse(w.begin(), w.end());
          // prepend the prefix of the start state
          std::string pw; for (auto &pf : prefs) if (pf.q == x) { pw = pf.w; break; }
          fprintf(fd, "%s%s\n", pw.c_str(), w.c_str()); nw++; }
      fclose(fd); printf("dead words written: %lld\n", nw); }
    // reverse graph
    std::vector<int> rh(nd + 1, 0), re;
    { for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) rh[y + 1]++; }
      for (size_t x = 0; x < nd; x++) rh[x + 1] += rh[x];
      re.resize(rh[nd]); std::vector<int> fp(rh.begin(), rh.end() - 1);
      for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) re[fp[y]++] = (int)x; } }
    // states that can reach a dead state
    std::vector<char> codead(nd, 0); std::vector<int> sq;
    for (size_t q = 0; q < nd; q++) if (subsets[ds[q].sub].empty()) { codead[q] = 1; sq.push_back((int)q); }
    while (!sq.empty()) { int x = sq.back(); sq.pop_back(); for (int e = rh[x]; e < rh[x + 1]; e++) { int y = re[e]; if (!codead[y]) { codead[y] = 1; sq.push_back(y); } } }
    size_t ncodead = 0; for (size_t q = 0; q < nd; q++) ncodead += codead[q];
    size_t goodstart = 0; for (auto &pf : prefs) if (!codead[pf.q]) goodstart++;
    printf("states from which some word kills every run within Y: %zu of %zu; start sets that are never killed: %zu of %zu\n", ncodead, nd, goodstart, prefs.size()); fflush(stdout);
    // endings and seams
    struct Seam { std::string w; int ls; }; std::vector<Seam> seams;
    std::vector<char> cobad(nd);
    for (int KL = 1; KL <= LS; KL++) {
        std::vector<int> word(KL, 0); long long found_len = 0, words_len = 0;
        while (true) {
            bool okw = true; for (int i = 0; i + 1 < KL && okw; i++) if (!tightL(word[i], word[i + 1])) okw = false;
            if (okw) {
                // fin_u on Y
                std::vector<char> fin(NY, 0);
                { std::vector<int> cur, nx;
                  for (size_t i = 0; i < NY; i++) { cur.assign(1, Y[i]); for (int k = 0; k < KL && !cur.empty(); k++) { step(cur, word[k], nx); cur.swap(nx); }
                      for (int x : cur) if (completable(x)) { fin[i] = 1; break; } } }
                int sg = 0; for (int i = 0; i < KL; i++) sg += word[i] % 3;
                int h1 = word[0] / 3 + 1, g1 = word[0] % 3; int grneed = (((BMOD - sg) % 3) + 3) % 3;
                cobad = codead; sq.clear();
                for (size_t q = 0; q < nd; q++) { if (cobad[q]) continue; if (ds[q].gr != grneed) continue; if (!(g1 <= ds[q].lasth && ds[q].lasth <= g1 + h1)) continue;
                    bool f = false; for (int x : subsets[ds[q].sub]) if (fin[yid[x]]) { f = true; break; }
                    if (!f) { cobad[q] = 1; sq.push_back((int)q); } }
                while (!sq.empty()) { int x = sq.back(); sq.pop_back(); for (int e = rh[x]; e < rh[x + 1]; e++) { int y = re[e]; if (!cobad[y]) { cobad[y] = 1; sq.push_back(y); } } }
                std::string us; for (int l : word) us.push_back((char)(48 + l));
                for (auto &pf : prefs) { if (cobad[pf.q]) continue; if (!tightL(word[KL - 1], pf.w[0] - 48)) continue; seams.push_back({us + pf.w, KL}); found_len++; }
                words_len++;
            }
            int i = KL - 1; while (i >= 0 && word[i] == 5) { word[i] = 0; i--; }
            if (i < 0) break;
            word[i]++;
        }
        printf("endings of length %d: %lld words, seams found %lld\n", KL, words_len, found_len); fflush(stdout);
    }
    std::sort(seams.begin(), seams.end(), [](const Seam &a, const Seam &b) { if (a.w.size() != b.w.size()) return a.w.size() < b.w.size(); return a.w < b.w; });
    FILE *fo = fopen(outfile, "w"); long long kept = 0;
    { std::vector<std::unordered_set<std::string> > mins(64); std::string last;
      for (auto &sm : seams) { if (sm.w == last) continue; last = sm.w; bool has = false; int len = (int)sm.w.size();
          for (int l = 1; l < len && !has; l++) { if (mins[l].empty()) continue; for (int st = 0; st + l <= len && !has; st++) if (mins[l].count(sm.w.substr(st, l))) has = true; }
          if (has) continue; mins[len].insert(sm.w); kept++; if (fo) fprintf(fo, "%s %d\n", sm.w.c_str(), sm.ls); } }
    if (fo) fclose(fo);
    printf("universal seams found %zu, written (containing no shorter one) %lld\n", seams.size(), kept);
    return 0;
}
