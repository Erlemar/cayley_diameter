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

// General alphabet: a right-mover with need nu (0..2), gap g (0..GMAX), flag f (1: it stands behind a newer
// right-mover that entered just before it, i.e. it owes a return).  j stored triples are put into its gap.
static int GMAX = 5;
static bool add_car(const Cfg &c, int nu, int g, int f, int j, Cfg &d) {
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    int nact = 0; for (int i = 0; i < len; i++) if (c[i]) nact++;
    if (nact >= KWIN || j > m) return false;
    if (f && nact == 0) return false;                 // its partner has already left the window
    d.clear();
    std::string body = c.substr(0, len);
    int age = nact;
    if (f) {
        // the newest right-mover present becomes newer than the entering one
        for (size_t i = 0; i < body.size(); i++) { unsigned char t = (unsigned char)body[i]; if (t && tage(t) == nact - 1) body[i] = (char)mk(tnu(t), nact); }
        age = nact - 1;
    }
    d.push_back((char)mk(nu, age));
    for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
    d.append(body); d.push_back((char)(m - j));
    normalize(d);
    return true;
}
static std::unordered_map<std::string, int> cfg_id; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > jsucc;
static int get_id(const Cfg &c) {
    auto it = cfg_id.find(c); if (it != cfg_id.end()) return it->second;
    int id = (int)cfgs.size(); cfg_id[c] = id; cfgs.push_back(c); jsucc.emplace_back();
    return id;
}
int main(int argc, char **argv) {
    KWIN = atoi(argv[1]); if (argc > 2) MCAP = atoi(argv[2]); if (argc > 3) GMAX = atoi(argv[3]);
    size_t maxdfa = argc > 4 ? (size_t)atoll(argv[4]) : 3000000;
    int NLET = 3 * (GMAX + 1) * 2;
    Cfg start; start.push_back((char)0);
    int sid = get_id(start);
    std::vector<char> jdone, canfin; std::vector<signed char> finstate;   // -1 unknown
    auto ensure = [&](int x) {
        if ((int)jdone.size() < (int)cfgs.size()) jdone.resize(cfgs.size(), 0);
        if (jdone[x]) return;
        jdone[x] = 1;
        std::vector<Cfg> out; Cfg cx = cfgs[x]; moves(cx, out);
        std::vector<int> js; for (auto &d : out) js.push_back(get_id(d));
        std::sort(js.begin(), js.end()); js.erase(std::unique(js.begin(), js.end()), js.end());
        jsucc[x] = js;
        if ((int)jdone.size() < (int)cfgs.size()) jdone.resize(cfgs.size(), 0);
    };
    // deterministic states: sets of configurations (right after a letter), reduced to the largest store per list
    std::unordered_map<std::string, int> subset_id; std::vector<std::vector<int> > subsets;
    auto reduce = [&](std::vector<int> &v) {
        std::unordered_map<std::string, int> best;
        for (int x : v) { const Cfg &c = cfgs[x]; std::string l = c.substr(0, c.size() - 1); auto it = best.find(l); if (it == best.end() || (unsigned char)cfgs[it->second].back() < (unsigned char)c.back()) best[l] = x; }
        v.clear(); for (auto &kv : best) v.push_back(kv.second);
        std::sort(v.begin(), v.end());
    };
    auto get_subset = [&](std::vector<int> &v) {
        std::string key((const char *)v.data(), v.size() * sizeof(int));
        auto it = subset_id.find(key); if (it != subset_id.end()) return it->second;
        int id = (int)subsets.size(); subset_id[key] = id; subsets.push_back(v);
        return id;
    };
    { std::vector<int> v0; v0.push_back(sid); get_subset(v0); }
    std::vector<int> depth; depth.push_back(0);
    size_t maxsub = 0; std::vector<long long> perlen(200, 0);
    std::vector<int> mark; int stamp = 0;
    for (size_t head = 0; head < subsets.size(); head++) {
        if (subsets.size() > maxdfa) { printf("limit of deterministic states reached at word length %d\n", depth[head]); break; }
        std::vector<int> cl; stamp++;
        { std::vector<int> st = subsets[head];
          if (mark.size() < cfgs.size() + 16) mark.resize(cfgs.size() * 2 + 1024, -1);
          for (int x : st) mark[x] = stamp;
          while (!st.empty()) { int x = st.back(); st.pop_back(); cl.push_back(x); ensure(x); if (mark.size() < cfgs.size() + 16) mark.resize(cfgs.size() * 2 + 1024, -1);
              std::vector<int> js = jsucc[x]; for (int y : js) if (mark[y] != stamp) { mark[y] = stamp; st.push_back(y); } } }
        for (int letter = 0; letter < NLET; letter++) {
            int f = letter % 2, g = (letter / 2) % (GMAX + 1), nu = letter / (2 * (GMAX + 1));
            std::vector<int> ns;
            for (int x : cl) for (int j = 0; j <= MCAP; j++) { Cfg d; Cfg cx = cfgs[x]; if (add_car(cx, nu, g, f, j, d)) ns.push_back(get_id(d)); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            if (ns.empty()) continue;
            reduce(ns);
            if (ns.size() > maxsub) maxsub = ns.size();
            size_t before = subsets.size();
            int sub = get_subset(ns);
            if ((size_t)sub == before) { depth.push_back(depth[head] + 1); if (depth[head] + 1 < 200) perlen[depth[head] + 1]++; }
        }
    }
    printf("K=%d MCAP=%d GMAX=%d: configurations %zu, deterministic states %zu, largest subset %zu\n", KWIN, MCAP, GMAX, cfgs.size(), subsets.size(), maxsub);
    printf("new states by word length:"); for (int l = 1; l < 200; l++) if (perlen[l]) printf(" %d:%lld", l, perlen[l]); printf("\n");
    return 0;
}
