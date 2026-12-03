#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
static int KWIN, MCAP = 2;
typedef std::string Cfg;                 // tokens ..., last byte = m
static inline int tnu(unsigned char t) { return (t - 1) % 3; }
static inline int tage(unsigned char t) { return (t - 1) / 3; }
static inline unsigned char mk(int nu, int age) { return (unsigned char)(1 + nu + 3 * age); }
static void normalize(Cfg &c) {
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    std::string n; int run = 0;
    for (int i = 0; i <= len; i++) {
        if (i < len && c[i] == 0) { run++; continue; }
        while (run >= 6) { run -= 3; m++; }
        for (int j = 0; j < run; j++) n.push_back((char)0);
        run = 0;
        if (i < len) n.push_back(c[i]);
    }
    if (m > MCAP) m = MCAP;
    // renumber ages 0..k-1
    std::vector<int> ages; for (unsigned char t : n) if (t) ages.push_back(tage(t));
    std::sort(ages.begin(), ages.end());
    for (size_t i = 0; i < n.size(); i++) { unsigned char t = (unsigned char)n[i]; if (t) { int r = (int)(std::find(ages.begin(), ages.end(), tage(t)) - ages.begin()); n[i] = (char)mk(tnu(t), r); } }
    n.push_back((char)m); c.swap(n);
}
static bool accepting(const Cfg &c) {
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    int run = 0; bool pk = m >= 1;
    for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)c[i]; if (!t) { run++; if (run >= 3) pk = true; } else { if (tnu(t)) return false; run = 0; } }
    return pk;
}
static void moves(const Cfg &c, std::vector<Cfg> &out) {
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    std::vector<int> pos; for (int i = 0; i < len; i++) if (c[i]) pos.push_back(i);
    int nact = (int)pos.size();
    // JUMP
    for (int p = 0; p + 3 < len; p++) {
        unsigned char x = (unsigned char)c[p]; if (!x) continue;
        int larger = 0, which = -1;
        for (int i = 1; i <= 3; i++) { unsigned char u = (unsigned char)c[p + i]; if (u && tage(u) < tage(x)) { larger++; which = i; } }
        if (larger >= 2) continue;
        unsigned char w1 = (unsigned char)c[p + 1], w2 = (unsigned char)c[p + 2], w3 = (unsigned char)c[p + 3]; int nx = tnu(x);
        if (larger == 1) {
            unsigned char u = (unsigned char)c[p + which];
            if (tnu(x) == 0 || tnu(u) == 0) continue;
            unsigned char u2 = mk(tnu(u) - 1, tage(u)); nx--;
            if (which == 1) w1 = u2; else if (which == 2) w2 = u2; else w3 = u2;
        }
        Cfg d = c; d[p] = (char)w1; d[p + 1] = (char)w2; d[p + 2] = (char)w3; d[p + 3] = (char)mk(nx, tage(x));
        normalize(d); out.push_back(d);
    }
    // STORE
    {
        int i = 0;
        while (i < len) {
            if (c[i]) { i++; continue; }
            int j = i; while (j < len && c[j] == 0) j++;
            if (j - i >= 3) { Cfg d = c.substr(0, i) + c.substr(i + 3, len - i - 3); d.push_back((char)(m + 1)); normalize(d); out.push_back(d); }
            i = j;
        }
    }
    // RETIRE
    if (nact > 0) {
        int last = pos[nact - 1];
        if (tage((unsigned char)c[last]) == 0 && tnu((unsigned char)c[last]) == 0) { Cfg d = c.substr(0, last); d.push_back((char)m); normalize(d); out.push_back(d); }
        if (nact >= 2) {
            int x = pos[nact - 2];
            if (tage((unsigned char)c[x]) == 0 && tage((unsigned char)c[last]) == 1 && tnu((unsigned char)c[x]) == 0 && tnu((unsigned char)c[last]) == 0) { Cfg d = c.substr(0, x); d.push_back((char)m); normalize(d); out.push_back(d); }
        }
    }
}
// read a letter: new right-mover with need h, gap g + 3 j
static bool add_car(const Cfg &c, int h, int g, int j, Cfg &d) {
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    int nact = 0; for (int i = 0; i < len; i++) if (c[i]) nact++;
    if (nact >= KWIN || j > m) return false;
    d.clear(); d.push_back((char)mk(h, nact));
    for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
    d.append(c, 0, len); d.push_back((char)(m - j));
    normalize(d);
    return true;
}
static std::unordered_map<std::string, int> cfg_id; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > jsucc, jpred;
static std::vector<int> nxt;              // [cfg * 18 + letter * 3 + j], -1 impossible, -2 not computed
static std::vector<unsigned char> cmask;
static int get_id(const Cfg &c) {
    auto it = cfg_id.find(c); if (it != cfg_id.end()) return it->second;
    int id = (int)cfgs.size(); cfg_id[c] = id; cfgs.push_back(c);
    jsucc.emplace_back(); jpred.emplace_back(); for (int i = 0; i < 18; i++) nxt.push_back(-2); cmask.push_back(0);
    return id;
}
static inline int step(int lasth, int r, int h, int g) {
    if (lasth == 0) return 1;
    if (!(g <= lasth && lasth <= g + h)) return 0;
    if (g == 0 && h == lasth) { if (r >= 2) return 0; return r + 1; }
    return 1;
}
int main(int argc, char **argv) {
    KWIN = atoi(argv[1]); if (argc > 2) MCAP = atoi(argv[2]); int maxlen = argc > 3 ? atoi(argv[3]) : 14; size_t maxcfg = argc > 4 ? (size_t)atoll(argv[4]) : 30000000;
    Cfg start; start.push_back((char)0);
    int sid = get_id(start); cmask[sid] = 1;
    std::vector<int> queue; queue.push_back(sid);
    std::vector<unsigned char> expanded; std::vector<char> jdone;
    for (size_t head = 0; head < queue.size(); head++) {
        int x = queue[head];
        if (cfgs.size() > maxcfg) { printf("configuration limit\n"); return 1; }
        if (jdone.size() < cfgs.size()) { jdone.resize(cfgs.size(), 0); expanded.resize(cfgs.size(), 0); }
        if (!jdone[x]) {
            jdone[x] = 1;
            std::vector<Cfg> out; Cfg cx = cfgs[x]; moves(cx, out);
            std::vector<int> js; for (auto &d : out) js.push_back(get_id(d));
            std::sort(js.begin(), js.end()); js.erase(std::unique(js.begin(), js.end()), js.end());
            jsucc[x] = js;
        }
        if (jdone.size() < cfgs.size()) { jdone.resize(cfgs.size(), 0); expanded.resize(cfgs.size(), 0); }
        unsigned char todo = cmask[x] & ~expanded[x];
        expanded[x] |= todo;
        { std::vector<int> js = jsucc[x]; for (int y : js) if ((cmask[y] | todo) != cmask[y]) { cmask[y] |= todo; queue.push_back(y); } }
        for (int cb = 0; cb < 5; cb++) if (todo & (1 << cb)) {
            int lasth = cb == 0 ? 0 : (cb - 1) / 2 + 1, r = cb == 0 ? 0 : (cb - 1) % 2 + 1;
            for (int h = 1; h <= 2; h++) for (int g = 0; g <= 2; g++) {
                int r2 = step(lasth, r, h, g); if (!r2) continue;
                int letter = (h - 1) * 3 + g;
                for (int j = 0; j <= MCAP; j++) {
                    size_t ix = (size_t)x * 18 + letter * 3 + j;
                    if (nxt[ix] == -2) { Cfg d; Cfg cx = cfgs[x]; int v = add_car(cx, h, g, j, d) ? get_id(d) : -1; nxt[(size_t)x * 18 + letter * 3 + j] = v; }
                    int y = nxt[(size_t)x * 18 + letter * 3 + j];
                    if (y < 0) continue;
                    if (jdone.size() < cfgs.size()) { jdone.resize(cfgs.size(), 0); expanded.resize(cfgs.size(), 0); }
                    unsigned char bit = (unsigned char)(1 << (1 + (h - 1) * 2 + (r2 - 1)));
                    if ((cmask[y] | bit) != cmask[y]) { cmask[y] |= bit; queue.push_back(y); }
                }
            }
        }
    }

    size_t nc = cfgs.size();
    printf("K=%d MCAP=%d: configurations %zu\n", KWIN, MCAP, nc); fflush(stdout);
    // Killer words: shortest tight block-free words after which NO configuration survives, starting from the
    // set of ALL configurations (with every class of last letter that fits).  Breadth-first over subsets.
    struct Node { std::vector<int> set; int lasth, r; int parent, letter, len; };
    std::vector<Node> nodes; std::unordered_map<std::string, int> seen;
    auto keyof = [&](const std::vector<int> &v, int lasth, int r) { std::string k((const char *)v.data(), v.size() * sizeof(int)); k.push_back((char)lasth); k.push_back((char)r); return k; };
    for (int lasth = 1; lasth <= 2; lasth++) for (int r = 1; r <= 2; r++) {
        Node n0; for (size_t x = 0; x < nc; x++) if (cmask[x] & (1 << (1 + (lasth - 1) * 2 + (r - 1)))) n0.set.push_back((int)x);
        n0.lasth = lasth; n0.r = r; n0.parent = -1; n0.letter = -1; n0.len = 0; nodes.push_back(n0);
    }
    std::vector<int> mark(nc, -1); int stamp = 0; int shown = 0;
    for (size_t head = 0; head < nodes.size() && shown < 12; head++) {
        Node nd = nodes[head];
        if (nd.len >= maxlen || nodes.size() > 200000) continue;
        std::vector<int> cl; stamp++;
        { std::vector<int> st = nd.set; for (int x : st) mark[x] = stamp;
          while (!st.empty()) { int x = st.back(); st.pop_back(); cl.push_back(x); for (int y : jsucc[x]) if (mark[y] != stamp) { mark[y] = stamp; st.push_back(y); } } }
        for (int h = 1; h <= 2; h++) for (int g = 0; g <= 2; g++) {
            int r2 = step(nd.lasth, nd.r, h, g); if (!r2) continue;
            int letter = (h - 1) * 3 + g;
            std::vector<int> ns;
            for (int x : cl) for (int j = 0; j <= MCAP; j++) { int y = nxt[(size_t)x * 18 + letter * 3 + j]; if (y >= 0) ns.push_back(y); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            std::string k = keyof(ns, h, r2);
            if (seen.count(k)) continue;
            Node c; c.set = ns; c.lasth = h; c.r = r2; c.parent = (int)head; c.letter = letter; c.len = nd.len + 1;
            seen[k] = (int)nodes.size(); nodes.push_back(c);
            if (ns.empty() && shown < 12) {
                shown++; std::vector<int> w; int y = (int)nodes.size() - 1; int root = y;
                for (; nodes[y].parent >= 0; y = nodes[y].parent) w.push_back(nodes[y].letter);
                root = y;
                printf("killer word (after a right-mover with h=%d, run %d), read right to left:", nodes[root].lasth, nodes[root].r);
                for (int i = (int)w.size() - 1; i >= 0; i--) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3);
                printf("\n"); fflush(stdout);
            }
        }
    }
    printf("subset states explored: %zu\n", nodes.size());
    return 0;
}
