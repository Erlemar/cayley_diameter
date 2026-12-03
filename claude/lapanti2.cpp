// Universality of the exact-code lap after a prefix, by antichains (no determinisation, no safe set).
//
// Model: lapn_core.h (compressed exact codes).  After a word w the lap can be in a set S(w) of configurations.
// A word is accepted if some configuration of S(w) can be completed by internal moves (every code divisible by
// 3 and a packet).  Question: after the seed word, is EVERY tight continuation that brings the sum of g to BMOD
// (and has at least MINW letters) accepted?
// Antichain search for a counterexample: sets are explored breadth first; a set T is dropped if a set T' that
// was kept before, in the same class (h_prev, sum of g mod 3, depth class), is "smaller": every configuration
// of T' is dominated by one of T (same tokens and store, and credit, trailing zeros, zeros left behind at
// least as good).  Whatever is accepted from T' is then accepted from T, so a counterexample through T gives
// one through T'.  Inside a set only the configurations that are not dominated are kept.
//
// usage: lapanti2 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT seedword MINW [maxsets=300000] [verbose=0]
//   seedword "-": start from the empty list (every first letter)
#include "lapn_core.h"
#include <cstdint>
#include <deque>
typedef uint64_t u64;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static std::unordered_map<std::string, int> cfg_id; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > jsucc; static std::vector<char> jdone, accm;
static std::unordered_map<std::string, int> rest_id; static std::vector<int> c_rest; static std::vector<unsigned char> c_cr, c_pr, c_z;
static int get_id(const Cfg &c) {
    auto it = cfg_id.find(c); if (it != cfg_id.end()) return it->second;
    int id = (int)cfgs.size(); cfg_id[c] = id; cfgs.push_back(c); jsucc.emplace_back(); jdone.push_back(0); accm.push_back(0);
    unsigned char lb = (unsigned char)c[c.size() - 1]; std::string r = c.substr(0, c.size() - 1); int z = 0;
    while (!r.empty() && r[r.size() - 1] == 0) { r.pop_back(); z++; }
    r.push_back((char)mof(lb));
    auto it2 = rest_id.find(r); int rid; if (it2 == rest_id.end()) { rid = (int)rest_id.size(); rest_id[r] = rid; } else rid = it2->second;
    int tot = pkof(lb) ? 200 : tzof(lb) + z;
    c_rest.push_back(rid); c_cr.push_back((unsigned char)crof(lb)); c_pr.push_back((unsigned char)tot); c_z.push_back((unsigned char)z);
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
// can the configuration be completed by internal moves?
static bool completable(int x) {
    if (accm[x]) return accm[x] == 1;
    std::vector<int> one(1, x), cl; closure(one, cl);
    bool ok = false; for (int y : cl) if (accepting(cfgs[y])) { ok = true; break; }
    if (accm.size() < cfgs.size()) accm.resize(cfgs.size(), 0);
    accm[x] = ok ? 1 : 2; return ok;
}
static void prune(std::vector<int> &v) {
    if (v.size() < 2) return;
    std::sort(v.begin(), v.end(), [](int a, int b) { if (c_rest[a] != c_rest[b]) return c_rest[a] < c_rest[b]; if (c_cr[a] != c_cr[b]) return c_cr[a] > c_cr[b]; if (c_z[a] != c_z[b]) return c_z[a] > c_z[b]; return c_pr[a] > c_pr[b]; });
    std::vector<int> out; size_t i = 0;
    while (i < v.size()) {
        size_t j = i; size_t first = out.size();
        while (j < v.size() && c_rest[v[j]] == c_rest[v[i]]) {
            int x = v[j]; bool dom = false;
            for (size_t k = first; k < out.size() && !dom; k++) { int y = out[k]; if (c_cr[y] >= c_cr[x] && c_z[y] >= c_z[x] && c_pr[y] >= c_pr[x]) dom = true; }
            if (!dom) out.push_back(x);
            j++;
        }
        i = j;
    }
    v.swap(out);          // sorted by rest
}
// is A below B: every configuration of A is dominated by one of B (both sorted by rest)
static bool below(const std::vector<int> &A, const std::vector<int> &B) {
    size_t j = 0;
    for (size_t i = 0; i < A.size(); i++) {
        int x = A[i];
        while (j < B.size() && c_rest[B[j]] < c_rest[x]) j++;
        bool dom = false;
        for (size_t k = j; k < B.size() && c_rest[B[k]] == c_rest[x] && !dom; k++) { int y = B[k]; if (c_cr[y] >= c_cr[x] && c_z[y] >= c_z[x] && c_pr[y] >= c_pr[x]) dom = true; }
        if (!dom) return false;
    }
    return true;
}
int main(int argc, char **argv) {
    if (argc < 12) { fprintf(stderr, "usage: lapanti2 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT seedword MINW [maxsets] [verbose]\n"); return 1; }
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]); LMAX = atoi(argv[4]); MCAP = atoi(argv[5]);
    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]); std::string seedw = argv[10]; int MINW = atoi(argv[11]);
    size_t maxsets = argc > 12 ? (size_t)atoll(argv[12]) : 300000; int verbose = argc > 13 ? atoi(argv[13]) : 0;
    BUDG = 1; DUMPOK = 1;
    struct Node { std::vector<int> set; int lh, gr, depth, parent, letter; };
    std::vector<Node> nodes; std::deque<int> q;
    std::vector<std::vector<int> > cls(2 * 3 * (MINW + 1) + 8);     // class -> node ids kept
    auto clsid = [&](int lh, int gr, int depth) { return ((lh - 1) * 3 + gr) * (MINW + 1) + std::min(depth, MINW); };
    long long made = 0, dropped = 0, bad = 0, dead = 0; size_t maxset = 0; int firstbad = -1, firstdead = -1;
    auto word_of = [&](int v) { std::string w; for (int x = v; x >= 0 && nodes[x].parent >= -1 && nodes[x].letter >= 0; x = nodes[x].parent) { w = std::to_string(nodes[x].letter / 3 + 1) + ";" + std::to_string(nodes[x].letter % 3) + " " + w; if (nodes[x].parent < 0) break; } return w; };
    std::vector<int> memb; int stamp2 = 0;
    auto offer = [&](std::vector<int> &set, int lh, int gr, int depth, int parent, int letter) {
        made++;
        if (set.empty()) { dead++; if (firstdead < 0) { Node n; n.lh = lh; n.gr = gr; n.depth = depth; n.parent = parent; n.letter = letter; nodes.push_back(n); firstdead = (int)nodes.size() - 1; } return; }
        // one traversal of the closure; a member that is reached from another member is not maximal
        stampv++; stamp2++;
        if (markv.size() < cfgs.size() + 16) markv.resize(cfgs.size() * 2 + 1024, 0);
        if (memb.size() < markv.size()) memb.resize(markv.size(), 0);
        for (int x : set) memb[x] = stamp2;
        std::vector<int> stack, maxel; std::vector<char> nonmax;
        std::unordered_set<int> lost;
        for (int root : set) {
            if (markv[root] == stampv) { lost.insert(root); continue; }
            markv[root] = stampv; stack.push_back(root);
            while (!stack.empty()) { int x = stack.back(); stack.pop_back(); ensure(x);
                if (markv.size() < cfgs.size() + 16) { markv.resize(cfgs.size() * 2 + 1024, 0); memb.resize(markv.size(), 0); }
                for (int y : jsucc[x]) { if (memb[y] == stamp2 && y != root) lost.insert(y); if (markv[y] != stampv) { markv[y] = stampv; stack.push_back(y); } } }
        }
        for (int x : set) if (!lost.count(x)) maxel.push_back(x);
        std::sort(maxel.begin(), maxel.end());
        int ci = clsid(lh, gr, depth);
        for (int v : cls[ci]) { bool all = true; for (int x : nodes[v].set) if (markv[x] != stampv) { all = false; break; } if (all) { dropped++; return; } }
        Node n; n.set = maxel; n.lh = lh; n.gr = gr; n.depth = depth; n.parent = parent; n.letter = letter;
        nodes.push_back(std::move(n)); int id = (int)nodes.size() - 1; cls[ci].push_back(id); q.push_back(id);
        if (maxel.size() > maxset) maxset = maxel.size();
        if (gr == BMOD && depth >= MINW) { bool ok = false; for (int x : nodes[id].set) if (completable(x)) { ok = true; break; } if (!ok) { bad++; if (firstbad < 0) firstbad = id; } }
    };
    // the seed
    {
        Cfg c; c.push_back((char)mklast(0, 0, 0, CINIT)); std::vector<int> cur(1, get_id(c)); int lh = 0, gr = 0;
        if (seedw != "-") {
            for (char ch : seedw) { int letter = ch - 48; std::vector<int> cl, nx; closure(cur, cl);
                for (int x : cl) for (int j = 0; j <= MCAP; j++) { Cfg dd; Cfg cx = cfgs[x]; if (add_letter(cx, letter / 3 + 1, letter % 3, j, dd)) nx.push_back(get_id(dd)); }
                std::sort(nx.begin(), nx.end()); nx.erase(std::unique(nx.begin(), nx.end()), nx.end()); cur.swap(nx); lh = letter / 3 + 1; gr = (gr + letter % 3) % 3; }
            offer(cur, lh, gr, 0, -1, -1);
        } else {
            for (int letter = 0; letter < 6; letter++) { std::vector<int> nx; Cfg cx = cfgs[cur[0]];
                for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_letter(cx, letter / 3 + 1, letter % 3, j, dd)) nx.push_back(get_id(dd)); }
                offer(nx, letter / 3 + 1, letter % 3, 1, -1, letter); }
        }
    }
    size_t done = 0;
    while (!q.empty()) {
        int v = q.front(); q.pop_front(); done++;
        if (nodes.size() > maxsets) { printf("more than %zu sets kept: stopped\n", maxsets); break; }
        std::vector<int> cl; { std::vector<int> T = nodes[v].set; closure(T, cl); }
        int lh0 = nodes[v].lh, gr0 = nodes[v].gr, d0 = nodes[v].depth;
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3; if (!(g <= lh0 && lh0 <= g + h)) continue;
            std::vector<int> nx;
            for (int x : cl) for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_letter(cfgs[x], h, g, j, dd)) nx.push_back(get_id(dd)); }
            std::sort(nx.begin(), nx.end()); nx.erase(std::unique(nx.begin(), nx.end()), nx.end());
            offer(nx, h, (gr0 + g) % 3, d0 + 1, v, letter);
        }
        if (verbose && (done & 0x3FF) == 0) { fprintf(stderr, "  expanded %zu, kept %zu, dropped %lld, configurations %zu, largest set %zu, bad %lld, dead %lld\n", done, nodes.size(), dropped, cfgs.size(), maxset, bad, dead); }
    }
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d MCAP=%d RSTR=%d SMAX=%d CMAX=%d CINIT=%d seed %s, at least %d more letters:\n", BMOD, KMOV, LEFT, LMAX, MCAP, RSTR, SMAX, CMAX, CINIT, seedw.c_str(), MINW);
    printf("  sets made %lld, kept %zu, dropped as larger than a kept one %lld, expanded %zu, configurations met %zu, largest set %zu\n", made, nodes.size(), dropped, done, cfgs.size(), maxset);
    printf("  sets that cannot be completed although the ring may end there: %lld;  continuations after which no run is left: %lld\n", bad, dead);
    if (firstbad >= 0) printf("  first word that cannot be completed: %s\n", word_of(firstbad).c_str());
    if (firstdead >= 0) printf("  first word with no run: %s\n", word_of(firstdead).c_str());
    if (q.empty() && !bad && !dead) printf("  UNIVERSAL: every tight continuation is accepted\n");
    return 0;
}
