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
// usage: lapyanti BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT Yfile LU LS outfile deadfile [maxstates=3000000] [GMIN=0] [MINW=6] [ONLY]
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
    int GMIN = argc > 16 ? atoi(argv[16]) : 0;      // only prefixes with at least this total gap are used as starts
    int MINW = argc > 17 ? atoi(argv[17]) : 6;      // endings are only tested after this many letters behind the prefix
    std::string ONLY = argc > 18 ? argv[18] : "";       // only this prefix as start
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
    // ---- antichain exploration.  A node is (set of configurations of Y, h_prev, sum of g mod 3, depth class).
    // Y is not closed under domination, so inside Y the sets are compared by plain inclusion (sorted by id)
    auto below = [&](const std::vector<int> &A, const std::vector<int> &B) { return A.size() <= B.size() && std::includes(B.begin(), B.end(), A.begin(), A.end()); };
    struct Node { std::vector<int> set; int lh, gr, depth, parent, letter; std::string pw; };
    std::vector<Node> nodes; std::deque<int> q;
    std::vector<std::vector<int> > cls(2 * 3 * (MINW + 1) + 8);
    auto clsid = [&](int lh, int gr, int depth) { return ((lh - 1) * 3 + gr) * (MINW + 1) + std::min(depth, MINW); };
    long long made = 0, dropped = 0; size_t maxset = 0; std::vector<int> deadnodes;
    auto offer = [&](std::vector<int> &set, int lh, int gr, int depth, int parent, int letter, const std::string &pw) {
        made++;
        if (set.empty()) { Node n; n.lh = lh; n.gr = gr; n.depth = depth; n.parent = parent; n.letter = letter; n.pw = pw; nodes.push_back(n); deadnodes.push_back((int)nodes.size() - 1); return; }
        int ci = clsid(lh, gr, depth);
        for (int v : cls[ci]) if (below(nodes[v].set, set)) { dropped++; return; }
        Node n; n.set = set; n.lh = lh; n.gr = gr; n.depth = depth; n.parent = parent; n.letter = letter; n.pw = pw;
        nodes.push_back(std::move(n)); int id = (int)nodes.size() - 1; cls[ci].push_back(id); q.push_back(id);
        if (set.size() > maxset) maxset = set.size();
    };
    // start sets
    size_t nstart = 0, nostart = 0, skipped = 0;
    {
        struct PNode { std::vector<int> w; std::vector<int> set; };
        std::vector<PNode> cur; { PNode n; n.set.push_back(c0); cur.push_back(n); }
        for (int len = 1; len <= LU; len++) {
            std::vector<PNode> nxt;
            for (auto &nd : cur) for (int letter = 0; letter < 6; letter++) {
                if (!nd.w.empty() && !tightL(nd.w.back(), letter)) continue;
                PNode n2; n2.w = nd.w; n2.w.push_back(letter); step(nd.set, letter, n2.set);
                if (n2.set.empty()) continue;
                nxt.push_back(std::move(n2));
            }
            cur.swap(nxt);
        }
        for (auto &nd : cur) {
            int sg = 0; std::string ws; for (int l : nd.w) { ws.push_back((char)(48 + l)); sg += l % 3; }
            if (sg < GMIN) { skipped++; continue; }
            if (!ONLY.empty() && ws != ONLY) { skipped++; continue; }
            std::vector<int> t; for (int x : nd.set) if (yid[x] >= 0) t.push_back(x);
            if (t.empty()) { nostart++; continue; }
            nstart++; offer(t, nd.w.back() / 3 + 1, sg % 3, 0, -1, -1, ws);
        }
        printf("prefixes of %d letters with total gap at least %d: %zu with a start set in Y, %zu without (others skipped: %zu)\n", LU, GMIN, nstart, nostart, skipped); fflush(stdout);
    }
    size_t done = 0; bool capped = false;
    while (!q.empty()) {
        int v = q.front(); q.pop_front(); done++;
        if (nodes.size() > maxstates) { capped = true; break; }
        std::vector<int> st = nodes[v].set; int lh0 = nodes[v].lh, gr0 = nodes[v].gr, d0 = nodes[v].depth;
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3; if (!(g <= lh0 && lh0 <= g + h)) continue;
            std::vector<int> ns;
            for (int x : st) { const std::vector<int> &sc = ysucc[(size_t)yid[x] * 6 + letter]; ns.insert(ns.end(), sc.begin(), sc.end()); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            offer(ns, h, (gr0 + g) % 3, d0 + 1, v, letter, "");
        }
    }
    size_t kept = 0; for (auto &c : cls) kept += c.size();
    printf("antichain: sets made %lld, kept %zu%s, dropped %lld, expanded %zu, largest set %zu; words with no run within Y: %zu\n", made, kept, capped ? " (CAPPED)" : "", dropped, done, maxset, deadnodes.size()); fflush(stdout);
    auto word_of = [&](int v) { std::string w; int x = v; while (nodes[x].parent >= 0) { w.push_back((char)(48 + nodes[x].letter)); x = nodes[x].parent; } std::reverse(w.begin(), w.end()); return nodes[x].pw + w; };
    { FILE *fd = fopen(deadfile, "w"); size_t nw = 0; for (int v : deadnodes) { if (nw >= 3000) break; fprintf(fd, "%s\n", word_of(v).c_str()); nw++; } fclose(fd);
      if (!deadnodes.empty()) printf("shortest word with no run within Y: %s\n", word_of(deadnodes[0]).c_str()); }
    if (capped) return 2;
    // ---- endings: which of them can be finished from every kept set (after MINW letters)?
    FILE *fo = fopen(outfile, "w"); long long good = 0, words = 0;
    for (int KL = 1; KL <= LS; KL++) {
        std::vector<int> word(KL, 0); long long goodlen = 0, wordslen = 0;
        while (true) {
            bool okw = true; for (int i = 0; i + 1 < KL && okw; i++) if (!tightL(word[i], word[i + 1])) okw = false;
            if (okw) {
                std::vector<char> fin(NY, 0);
                { std::vector<int> cur, nx;
                  for (size_t i = 0; i < NY; i++) { cur.assign(1, Y[i]); for (int k = 0; k < KL && !cur.empty(); k++) { step(cur, word[k], nx); cur.swap(nx); }
                      for (int x : cur) if (completable(x)) { fin[i] = 1; break; } } }
                int sg = 0; for (int i = 0; i < KL; i++) sg += word[i] % 3;
                int h1 = word[0] / 3 + 1, g1 = word[0] % 3; int grneed = (((BMOD - sg) % 3) + 3) % 3; long long nbad = 0;
                for (int lh = 1; lh <= 2; lh++) { if (!(g1 <= lh && lh <= g1 + h1)) continue;
                    for (int v : cls[clsid(lh, grneed, MINW)]) { bool f = false; for (int x : nodes[v].set) if (fin[yid[x]]) { f = true; break; } if (!f) nbad++; } }
                std::string us; for (int l : word) us.push_back((char)(48 + l));
                wordslen++; if (!nbad && deadnodes.empty()) { goodlen++; fprintf(fo, "%s\n", us.c_str()); }
            }
            int i = KL - 1; while (i >= 0 && word[i] == 5) { word[i] = 0; i--; }
            if (i < 0) break;
            word[i]++;
        }
        printf("endings of length %d: %lld words, finished from every kept set: %lld\n", KL, wordslen, goodlen); fflush(stdout);
        good += goodlen; words += wordslen;
    }
    fclose(fo);
    printf("good endings written: %lld\n", good);
    return 0;
}
