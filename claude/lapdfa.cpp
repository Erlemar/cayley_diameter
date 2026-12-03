#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
static int KWIN, MCAP = 2, INF = 0;      // INF = 1: unlimited store; a right-mover may then leave only with a gap of at most 2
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
    if (INF) m = 0;
    // renumber ages 0..k-1
    std::vector<int> ages; for (unsigned char t : n) if (t) ages.push_back(tage(t));
    std::sort(ages.begin(), ages.end());
    for (size_t i = 0; i < n.size(); i++) { unsigned char t = (unsigned char)n[i]; if (t) { int r = (int)(std::find(ages.begin(), ages.end(), tage(t)) - ages.begin()); n[i] = (char)mk(tnu(t), r); } }
    n.push_back((char)m); c.swap(n);
}
static bool accepting(const Cfg &c) {
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    int run = 0; bool pk = m >= 1 || INF;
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
        if (tage((unsigned char)c[last]) == 0 && tnu((unsigned char)c[last]) == 0 && (!INF || len - 1 - last <= 2)) { Cfg d = c.substr(0, last); d.push_back((char)m); normalize(d); out.push_back(d); }
        if (nact >= 2) {
            int x = pos[nact - 2];
            if (tage((unsigned char)c[x]) == 0 && tage((unsigned char)c[last]) == 1 && tnu((unsigned char)c[x]) == 0 && tnu((unsigned char)c[last]) == 0 && (!INF || (len - 1 - last <= 2 && last - x - 1 <= 2))) { Cfg d = c.substr(0, x); d.push_back((char)m); normalize(d); out.push_back(d); }
        }
    }
}
// read a letter: new right-mover with need h, gap g + 3 j
static bool add_car(const Cfg &c, int h, int g, int j, Cfg &d) {
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    int nact = 0; for (int i = 0; i < len; i++) if (c[i]) nact++;
    if (nact >= KWIN || (!INF && j > m)) return false;
    d.clear(); d.push_back((char)mk(h, nact));
    for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
    d.append(c, 0, len); d.push_back((char)(INF ? 0 : m - j));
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
    size_t maxdfa = argc > 5 ? (size_t)atoll(argv[5]) : 2000000;
    int INITM = argc > 8 ? atoi(argv[8]) : 0;     // stored triples at the start of the lap
    if (INITM < 0) { INF = 1; INITM = 0; }
    Cfg start; start.push_back((char)INITM);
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
    // which configurations can be finished by moves alone
    for (size_t x = 0; x < nc; x++) for (int y : jsucc[x]) jpred[y].push_back((int)x);
    std::vector<char> canfin(nc, 0);
    { std::vector<int> st; for (size_t x = 0; x < nc; x++) if (accepting(cfgs[x])) { canfin[x] = 1; st.push_back((int)x); }
      while (!st.empty()) { int x = st.back(); st.pop_back(); for (int y : jpred[x]) if (!canfin[y]) { canfin[y] = 1; st.push_back(y); } } }
    // Subset construction from the empty configuration.  A deterministic state = (set of configurations right
    // after a letter, class of the last letter, parity).  Sets are reduced: for equal token lists only the largest
    // store is kept.  Count the states and the words (by length) whose set cannot be finished although the
    // parity is even.
    std::unordered_map<std::string, int> subset_id; std::vector<std::vector<int> > subsets; std::vector<char> subfin;
    auto reduce = [&](std::vector<int> &v) {
        // keep, for each list, the configuration with the largest m
        std::unordered_map<std::string, int> best;
        for (int x : v) { const Cfg &c = cfgs[x]; std::string l = c.substr(0, c.size() - 1); auto it = best.find(l); if (it == best.end() || (unsigned char)cfgs[it->second].back() < (unsigned char)c.back()) best[l] = x; }
        v.clear(); for (auto &kv : best) v.push_back(kv.second);
        std::sort(v.begin(), v.end());
    };
    auto get_subset = [&](std::vector<int> &v) {
        std::string key((const char *)v.data(), v.size() * sizeof(int));
        auto it = subset_id.find(key); if (it != subset_id.end()) return it->second;
        int id = (int)subsets.size(); subset_id[key] = id; subsets.push_back(v);
        char f = 0; for (int x : v) if (canfin[x]) { f = 1; break; }
        subfin.push_back(f);
        return id;
    };
    struct D { int sub, lasth, r, par, len; };
    std::vector<int> trans;      // [state * 6 + letter] = target state or -1
    std::vector<D> ds; std::unordered_map<long long, int> dmap;
    auto dkey = [&](int sub, int lasth, int r, int par) { return (((long long)sub * 3 + lasth) * 3 + r) * 2 + par; };
    { std::vector<int> v0; v0.push_back(sid); int s0 = get_subset(v0); ds.push_back({s0, 0, 0, 0, 0}); dmap[dkey(s0, 0, 0, 0)] = 0; }
    std::vector<int> mark(nc, -1); int stamp = 0; size_t maxsub = 0;
    std::vector<long long> perlen(64, 0), badlen(64, 0);
    for (size_t head = 0; head < ds.size(); head++) {
        D d = ds[head];
        if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
        if (ds.size() > maxdfa) { printf("limit of deterministic states reached at word length %d\n", d.len); break; }
        if (d.len >= maxlen) continue;
        std::vector<int> cl; stamp++;
        { std::vector<int> st = subsets[d.sub]; for (int x : st) mark[x] = stamp;
          while (!st.empty()) { int x = st.back(); st.pop_back(); cl.push_back(x); for (int y : jsucc[x]) if (mark[y] != stamp) { mark[y] = stamp; st.push_back(y); } } }
        for (int h = 1; h <= 2; h++) for (int g = 0; g <= 2; g++) {
            int r2 = step(d.lasth, d.r, h, g); if (!r2) continue;
            int letter = (h - 1) * 3 + g;
            std::vector<int> ns;
            for (int x : cl) for (int j = 0; j <= MCAP; j++) { int y = nxt[(size_t)x * 18 + letter * 3 + j]; if (y >= 0) ns.push_back(y); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            reduce(ns);
            if (ns.size() > maxsub) maxsub = ns.size();
            int sub = get_subset(ns); int par = (d.par + h) & 1;
            long long k = dkey(sub, h, r2, par);
            if (dmap.count(k)) { trans[head * 6 + letter] = dmap[k]; continue; }
            trans[head * 6 + letter] = (int)ds.size();
            dmap[k] = (int)ds.size(); ds.push_back({sub, h, r2, par, d.len + 1});
            perlen[d.len + 1]++; if (par == 0 && !subfin[sub]) badlen[d.len + 1]++;
        }
    }
    printf("deterministic states %zu, subsets %zu, largest subset %zu\n", ds.size(), subsets.size(), maxsub);
    {
        size_t nd = ds.size(); trans.resize(nd * 6, -1);
        // rejecting: even parity and no configuration of the set can be finished.  Unsafe = some continuation
        // leads to a rejecting state.
        std::vector<std::vector<int> > rev(nd);
        for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) rev[y].push_back((int)x); }
        std::vector<char> unsafe(nd, 0); std::vector<int> st; size_t nrej = 0;
        for (size_t x = 0; x < nd; x++) if (ds[x].len > 0 && ds[x].par == 0 && !subfin[ds[x].sub]) { unsafe[x] = 1; st.push_back((int)x); nrej++; }
        while (!st.empty()) { int x = st.back(); st.pop_back(); for (int y : rev[x]) if (!unsafe[y]) { unsafe[y] = 1; st.push_back(y); } }
        size_t nun = 0; for (size_t x = 0; x < nd; x++) nun += unsafe[x];
        printf("rejecting states %zu, unsafe states %zu, safe states %zu\n", nrej, nun, nd - nun);
        std::vector<int> depth(nd, -1); std::vector<int> order; depth[0] = 0; order.push_back(0);
        std::vector<long long> cnt(64, 0);
        for (size_t i = 0; i < order.size(); i++) { int x = order[i]; if (!unsafe[x]) continue; for (int l = 0; l < 6; l++) { int y = trans[(size_t)x * 6 + l]; if (y >= 0 && unsafe[y] && depth[y] < 0) { depth[y] = depth[x] + 1; order.push_back(y); if (depth[y] < 64) cnt[depth[y]]++; } } }
        printf("unsafe states reachable through unsafe states only: %zu; by first depth:", order.size());
        for (int l = 1; l < 64; l++) if (cnt[l]) printf(" %d:%lld", l, cnt[l]);
        printf("\n");
        std::vector<char> in(nd, 0); for (int x : order) if (unsafe[x]) in[x] = 1;
        std::vector<int> indeg(nd, 0);
        for (int x : order) if (in[x]) for (int l = 0; l < 6; l++) { int y = trans[(size_t)x * 6 + l]; if (y >= 0 && in[y]) indeg[y]++; }
        std::vector<int> q; for (int x : order) if (in[x] && indeg[x] == 0) q.push_back(x);
        while (!q.empty()) { int x = q.back(); q.pop_back(); for (int l = 0; l < 6; l++) { int y = trans[(size_t)x * 6 + l]; if (y >= 0 && in[y]) { if (--indeg[y] == 0) q.push_back(y); } } }
        size_t ncyc = 0; for (int x : order) if (in[x] && indeg[x] > 0) ncyc++;
        printf("unsafe states on or behind a cycle of unsafe states: %zu\n", ncyc);
    }
    {
        // Universal endings.  Rlong = states reached by words of length >= 30.  A word sigma is a universal
        // ending if from every state of Rlong on which sigma can be read, with even parity at the end, the state
        // reached is accepting.  A ring that contains sigma can then be cut right behind sigma.
        size_t nd = ds.size();
        std::vector<char> cur(nd, 0); cur[0] = 1;
        for (int it = 0; it < 30; it++) { std::vector<char> nx(nd, 0); for (size_t x = 0; x < nd; x++) if (cur[x]) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) nx[y] = 1; } cur.swap(nx); }
        // close under further letters
        { std::vector<int> st; for (size_t x = 0; x < nd; x++) if (cur[x]) st.push_back((int)x);
          while (!st.empty()) { int x = st.back(); st.pop_back(); for (int l = 0; l < 6; l++) { int y = trans[(size_t)x * 6 + l]; if (y >= 0 && !cur[y]) { cur[y] = 1; st.push_back(y); } } } }
        size_t nlong = 0; for (size_t x = 0; x < nd; x++) nlong += cur[x];
        printf("states reached by long words: %zu of %zu\n", nlong, nd);
        int maxsig = 5; long long nuniv = 0;
        std::vector<int> sig;
        std::vector<std::vector<int> > univ;
        // enumerate sigma by depth-first search over letters
        struct Rec { static void go(std::vector<int> &sig, int maxsig, const std::vector<char> &cur, const std::vector<int> &trans, const std::vector<D> &ds, const std::vector<char> &subfin, size_t nd, long long &nuniv, std::vector<std::vector<int> > &univ) {
            if (!sig.empty()) {
                long long applicable = 0, viol = 0;
                for (size_t x = 0; x < nd; x++) if (cur[x]) {
                    int y = (int)x; for (int l : sig) { y = trans[(size_t)y * 6 + l]; if (y < 0) break; }
                    if (y < 0) continue;
                    if (ds[y].par != 0) continue;
                    applicable++; if (!subfin[ds[y].sub]) viol++;
                }
                if (applicable > 0 && viol == 0) {
                    // minimal: no proper suffix is universal
                    bool minimal = true;
                    for (auto &u : univ) if (u.size() < sig.size() && std::equal(u.begin(), u.end(), sig.end() - u.size())) minimal = false;
                    if (minimal) { univ.push_back(sig); nuniv++; }
                }
            }
            if ((int)sig.size() >= maxsig) return;
            for (int l = 0; l < 6; l++) { sig.push_back(l); go(sig, maxsig, cur, trans, ds, subfin, nd, nuniv, univ); sig.pop_back(); }
        } };
        // shorter words first so that minimality can be tested: iterate by length
        for (int len = 1; len <= maxsig; len++) {
            std::vector<int> w(len, 0);
            while (true) {
                // tightness inside sigma: prefix letters must be readable; test through the automaton only
                long long applicable = 0, viol = 0;
                for (size_t x = 0; x < nd; x++) if (cur[x]) {
                    int y = (int)x; for (int l : w) { y = trans[(size_t)y * 6 + l]; if (y < 0) break; }
                    if (y < 0) continue;
                    if (ds[y].par != 0) continue;
                    applicable++; if (!subfin[ds[y].sub]) viol++;
                }
                if (applicable > 0 && viol == 0) {
                    bool minimal = true;
                    for (auto &u : univ) if (u.size() < w.size() && std::equal(u.begin(), u.end(), w.end() - u.size())) minimal = false;
                    if (minimal) univ.push_back(w);
                }
                int i = len - 1; while (i >= 0 && w[i] == 5) { w[i] = 0; i--; }
                if (i < 0) break;
                w[i]++;
            }
        }
        printf("minimal universal endings up to length %d: %zu\n", maxsig, univ.size());
        for (auto &u : univ) { printf("   "); for (int l : u) printf(" %d;%d", l / 3 + 1, l % 3); printf("\n"); }
    }
    {
        // Universal seams.  A seam is a pair (u, sigma): u = the first LU letters read, sigma = the last LS letters
        // read.  It is universal if every word u x sigma with even parity is accepted.  In the ring the seam is
        // the factor "sigma u" (reading order), and a ring containing it is certified when cut between them.
        size_t nd = ds.size(); int LU = 2, LS = 3;
        int nu_words = 1; for (int i = 0; i < LU; i++) nu_words *= 6;
        int ns_words = 1; for (int i = 0; i < LS; i++) ns_words *= 6;
        long long nuniv = 0, npairs = 0;
        std::vector<std::string> universal;
        for (int uc = 0; uc < nu_words; uc++) {
            int q = 0; int c = uc; std::vector<int> u(LU); for (int i = LU - 1; i >= 0; i--) { u[i] = c % 6; c /= 6; }
            for (int l : u) { if (q >= 0) q = trans[(size_t)q * 6 + l]; }
            if (q < 0) continue;
            std::vector<char> R(nd, 0); std::vector<int> st; R[q] = 1; st.push_back(q);
            while (!st.empty()) { int x = st.back(); st.pop_back(); for (int l = 0; l < 6; l++) { int y = trans[(size_t)x * 6 + l]; if (y >= 0 && !R[y]) { R[y] = 1; st.push_back(y); } } }
            for (int sc = 0; sc < ns_words; sc++) {
                int c2 = sc; std::vector<int> sg(LS); for (int i = LS - 1; i >= 0; i--) { sg[i] = c2 % 6; c2 /= 6; }
                // sigma followed by u must be tight (cyclic neighbours): the last letter of sigma is on the left of... reading order: sigma then u
                { int prev = sg[LS - 1], cur = u[0]; int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; if (!(g <= hp && hp <= g + h)) continue; }
                long long app = 0, viol = 0;
                for (size_t x = 0; x < nd; x++) if (R[x]) {
                    int y = (int)x; for (int l : sg) { y = trans[(size_t)y * 6 + l]; if (y < 0) break; }
                    if (y < 0 || ds[y].par != 0) continue;
                    app++; if (!subfin[ds[y].sub]) viol++;
                }
                if (app == 0) continue;
                npairs++;
                if (viol == 0) {
                    nuniv++;
                    std::string k; for (int l : sg) k += std::to_string(l / 3 + 1) + ";" + std::to_string(l % 3) + " ";
                    k += "| "; for (int l : u) k += std::to_string(l / 3 + 1) + ";" + std::to_string(l % 3) + " ";
                    universal.push_back(k);
                }
            }
        }
        printf("seams (last %d letters | first %d letters): %lld possible, %lld universal\n", LS, LU, npairs, nuniv);
        FILE *fo = fopen("C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/universal_seams.txt", "w");
        if (fo) { for (auto &k : universal) fprintf(fo, "%s\n", k.c_str()); fclose(fo); }
    }
    {
        // Shortest rejected word for a given seam: u = first letters, sigma = last letters (letters as indices
        // (h-1)*3+g; here u = 2;2 2;2 and sigma = 2;2 2;2 2;2, then u = 1;2 2;1 and sigma = 2;1 1;2 2;1).
        size_t nd = ds.size();
        int seams[2][5] = { {5, 5, 5, 5, 5}, {2, 4, 4, 2, 4} };
        for (int si = 0; si < 2; si++) {
            int q = 0; for (int i = 0; i < 2 && q >= 0; i++) q = trans[(size_t)q * 6 + seams[si][i]];
            if (q < 0) { printf("seam %d: start not readable\n", si); continue; }
            std::vector<int> par(nd, -2), let(nd, -1); std::vector<int> order; par[q] = -1; order.push_back(q);
            int hit = -1;
            for (size_t i = 0; i < order.size() && hit < 0; i++) {
                int x = order[i];
                int y = x; for (int k = 2; k < 5 && y >= 0; k++) y = trans[(size_t)y * 6 + seams[si][k]];
                if (y >= 0 && ds[y].par == 0 && !subfin[ds[y].sub]) { hit = x; break; }
                for (int l = 0; l < 6; l++) { int z = trans[(size_t)x * 6 + l]; if (z >= 0 && par[z] == -2) { par[z] = x; let[z] = l; order.push_back(z); } }
            }
            if (hit < 0) { printf("seam %d: no rejected word (universal)\n", si); continue; }
            std::vector<int> w; for (int x = hit; par[x] >= 0; x = par[x]) w.push_back(let[x]);
            printf("seam %d: shortest rejected word, %zu letters in the middle:", si, w.size());
            for (int i = 0; i < 2; i++) printf(" %d;%d", seams[si][i] / 3 + 1, seams[si][i] % 3);
            printf(" |");
            for (int i = (int)w.size() - 1; i >= 0; i--) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3);
            printf(" |");
            for (int i = 2; i < 5; i++) printf(" %d;%d", seams[si][i] / 3 + 1, seams[si][i] % 3);
            printf("\n");
        }
    }
    if (argc > 11 && atoi(argv[11]) > 0) {
        // Shifted runs.  NS consecutive origins: run k starts after k letters and reads the first k letters at the
        // end.  Breadth-first over tuples of states.  A closed word is BAD if every one of the NS runs rejects.
        // Reports the number of tuples and the shortest bad words.
        int NS = atoi(argv[11]); size_t nd = ds.size();
        trans.resize(nd * 6, -1);
        struct T { int q[6]; int first[6]; int len; int lastl; int parent; };
        std::vector<T> ts; std::unordered_map<std::string, int> seenT;
        auto keyT = [&](const T &t) { std::string k((const char *)t.q, sizeof(int) * NS); k.append((const char *)t.first, sizeof(int) * (NS - 1)); k.push_back((char)std::min(t.len, NS)); return k; };
        T t0; for (int i = 0; i < 6; i++) { t0.q[i] = -2; t0.first[i] = -1; } t0.q[0] = 0; t0.len = 0; t0.lastl = -1; t0.parent = -1;
        ts.push_back(t0); seenT[keyT(t0)] = 0;
        long long badcount = 0; int shown = 0; size_t maxT = argc > 12 ? (size_t)atoll(argv[12]) : 30000000;
        int NLONG = argc > 13 ? atoi(argv[13]) : 0;      // also report bad closings of words with at least NLONG letters
        std::vector<char> isbad; std::vector<int> succ;
        for (size_t head = 0; head < ts.size(); head++) {
            T t = ts[head];
            if (ts.size() > maxT) { printf("tuple limit reached\n"); break; }
            // closing test: word of length t.len >= NS, cyclically valid, even parity
            if (t.len >= NS + 2) {
                int firstl = t.first[0], lastl = t.lastl;
                int h = firstl / 3 + 1, g = firstl % 3, hp = lastl / 3 + 1;
                bool okc = (g <= hp && hp <= g + h);
                if (okc && t.q[0] >= 0 && ds[t.q[0]].par == 0) {
                    bool allrej = true;
                    for (int k = 0; k < NS && allrej; k++) {
                        int y = t.q[k];
                        for (int i = 0; i < k && y >= 0; i++) y = trans[(size_t)y * 6 + t.first[i]];
                        if (y >= 0 && subfin[ds[y].sub]) allrej = false;
                    }
                    if (allrej) {
                        if (isbad.size() <= head) isbad.resize(head + 1, 0);
                        isbad[head] = 1;
                        badcount++;
                        if (shown < 8) {
                            shown++; std::vector<int> w; for (int x = (int)head; ts[x].parent >= 0; x = ts[x].parent) w.push_back(ts[x].lastl);
                            printf("   bad word (%d consecutive origins fail), %zu right-movers:", NS, w.size());
                            for (int i = (int)w.size() - 1; i >= 0; i--) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3);
                            printf("\n"); fflush(stdout);
                        }
                    }
                }
            }
            for (int l = 0; l < 6; l++) {
                // runs 0..min(t.len, NS-1) have started and read this letter; run t.len + 1 starts behind it
                T u = t; u.len = t.len + 1; u.lastl = l; u.parent = (int)head;
                for (int k = 0; k < NS; k++) {
                    if (k <= t.len) { if (u.q[k] >= 0) u.q[k] = trans[(size_t)u.q[k] * 6 + l]; }
                    else if (k == t.len + 1) u.q[k] = 0;
                }
                if (t.len < NS - 1) u.first[t.len] = l;
                if (u.q[0] < 0) continue;                          // not a tight word when read from origin 0
                std::string k = keyT(u);
                if (NLONG) { if (succ.size() < (head + 1) * 6) succ.resize((head + 1) * 6, -1); }
                auto itk = seenT.find(k);
                if (itk != seenT.end()) { if (NLONG) succ[head * 6 + l] = itk->second; continue; }
                if (NLONG) succ[head * 6 + l] = (int)ts.size();
                seenT[k] = (int)ts.size(); ts.push_back(u);
            }
        }
        if (NLONG) {
            size_t nt = ts.size(); succ.resize(nt * 6, -1); isbad.resize(nt, 0);
            // the closing test above was made only for the first word reaching a tuple; it depends on the tuple
            // alone except for the condition on the length, so redo it for every tuple with len >= NS
            std::vector<char> level(nt, 0); level[0] = 1;
            for (int it = 0; it < NLONG; it++) { std::vector<char> nx(nt, 0); for (size_t x = 0; x < nt; x++) if (level[x]) for (int l = 0; l < 6; l++) { int y = succ[x * 6 + l]; if (y >= 0) nx[y] = 1; } level.swap(nx); }
            // close under further letters
            { std::vector<int> st; for (size_t x = 0; x < nt; x++) if (level[x]) st.push_back((int)x);
              while (!st.empty()) { int x = st.back(); st.pop_back(); for (int l = 0; l < 6; l++) { int y = succ[(size_t)x * 6 + l]; if (y >= 0 && !level[y]) { level[y] = 1; st.push_back(y); } } } }
            long long nlong = 0, nbadlong = 0; int shown2 = 0;
            for (size_t x = 0; x < nt; x++) if (level[x]) {
                nlong++;
                const T &t = ts[x];
                if (t.len < NS) continue;
                int firstl = t.first[0], lastl = t.lastl;
                int h = firstl / 3 + 1, g = firstl % 3, hp = lastl / 3 + 1;
                if (!(g <= hp && hp <= g + h)) continue;
                if (t.q[0] < 0 || ds[t.q[0]].par != 0) continue;
                bool allrej = true;
                for (int k = 0; k < NS && allrej; k++) { int y = t.q[k]; for (int i = 0; i < k && y >= 0; i++) y = trans[(size_t)y * 6 + t.first[i]]; if (y >= 0 && subfin[ds[y].sub]) allrej = false; }
                if (allrej) {
                    nbadlong++;
                    if (shown2 < 6) {
                        shown2++; std::vector<int> w; for (int z = (int)x; ts[z].parent >= 0; z = ts[z].parent) w.push_back(ts[z].lastl);
                        printf("   bad tuple reachable by long words; its shortest word (%zu letters):", w.size());
                        for (int i = (int)w.size() - 1; i >= 0; i--) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3);
                        printf("\n");
                    }
                }
            }
            printf("tuples reachable by words of at least %d letters: %lld, bad closings among them: %lld\n", NLONG, nlong, nbadlong);
        }
        printf("shifted runs: %d origins, tuples %zu, bad closings %lld\n", NS, ts.size(), badcount);
    }
    if (argc > 10 && atoi(argv[10]) >= 0) {
        // Universal seams inside the family "every gap equals G1": letters (1;G1) and (2;G1) only.
        // A seam (sigma | u), |u| = LU, |sigma| = LS, is universal if every word u x sigma over the two letters
        // with even parity is accepted.  A ring of the family that contains the factor sigma u is then certified.
        int G1 = atoi(argv[10]); size_t nd = ds.size(); int L2[2] = { G1, 3 + G1 };
        for (int LU = 1; LU <= 5; LU++) for (int LS = 1; LS <= 5; LS++) {
            std::vector<std::string> univ; long long npairs = 0;
            for (int uc = 0; uc < (1 << LU); uc++) {
                int q = 0; for (int i = 0; i < LU && q >= 0; i++) q = trans[(size_t)q * 6 + L2[(uc >> i) & 1]];
                if (q < 0) continue;
                std::vector<char> R(nd, 0); std::vector<int> st; R[q] = 1; st.push_back(q);
                while (!st.empty()) { int x = st.back(); st.pop_back(); for (int b = 0; b < 2; b++) { int y = trans[(size_t)x * 6 + L2[b]]; if (y >= 0 && !R[y]) { R[y] = 1; st.push_back(y); } } }
                for (int sc = 0; sc < (1 << LS); sc++) {
                    long long app = 0, viol = 0;
                    for (size_t x = 0; x < nd; x++) if (R[x]) {
                        int y = (int)x; for (int i = 0; i < LS && y >= 0; i++) y = trans[(size_t)y * 6 + L2[(sc >> i) & 1]];
                        if (y < 0 || ds[y].par != 0) continue;
                        app++; if (!subfin[ds[y].sub]) viol++;
                    }
                    if (app == 0) continue;
                    npairs++;
                    if (viol == 0) { std::string k; for (int i = 0; i < LS; i++) k += (char)('1' + ((sc >> i) & 1)); k += "|"; for (int i = 0; i < LU; i++) k += (char)('1' + ((uc >> i) & 1)); univ.push_back(k); }
                }
            }
            printf("gap %d family, seam (last %d | first %d): %zu universal of %lld:", G1, LS, LU, univ.size(), npairs);
            for (size_t i = 0; i < univ.size(); i++) printf(" %s", univ[i].c_str());
            printf("\n");
        }
    }
    if (argc > 14) {
        // Universal seams over the full tight alphabet, with bitsets.  u = first LU letters, sigma = last LS
        // letters; (sigma | u) is universal if every word u x sigma of even parity is accepted.
        // Writes the seams as words "sigma u" (letters 0..5) to seams_full.txt.
        int LU = atoi(argv[14]), LS = argc > 15 ? atoi(argv[15]) : 3; size_t nd = ds.size();
        size_t W64 = (nd + 63) / 64;
        int nsw = 1; for (int i = 0; i < LS; i++) nsw *= 6;
        int nuw = 1; for (int i = 0; i < LU; i++) nuw *= 6;
        // Bad_sigma: states from which sigma leads to an even rejecting state
        std::vector<std::vector<unsigned long long> > bad(nsw, std::vector<unsigned long long>(W64, 0));
        std::vector<char> sig_ok(nsw, 0);
        std::vector<std::vector<unsigned long long> > goodset(nsw, std::vector<unsigned long long>(W64, 0));
        for (int sc = 0; sc < nsw; sc++) {
            int c2 = sc; std::vector<int> sg(LS); for (int i = LS - 1; i >= 0; i--) { sg[i] = c2 % 6; c2 /= 6; }
            bool any = false;
            for (size_t x = 0; x < nd; x++) { int y = (int)x; for (int l : sg) { y = trans[(size_t)y * 6 + l]; if (y < 0) break; } if (y < 0) continue; any = true; if (ds[y].par == 0 && !subfin[ds[y].sub]) bad[sc][x >> 6] |= 1ULL << (x & 63); if (ds[y].par == 0 && subfin[ds[y].sub]) goodset[sc][x >> 6] |= 1ULL << (x & 63); }
            sig_ok[sc] = any;
        }
        FILE *fo = fopen("C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/seams_full.txt", "w");
        long long nuniv = 0, npairs = 0;
        std::vector<unsigned long long> R(W64);
        for (int uc = 0; uc < nuw; uc++) {
            int q = 0; int c = uc; std::vector<int> u(LU); for (int i = LU - 1; i >= 0; i--) { u[i] = c % 6; c /= 6; }
            for (int l : u) { if (q >= 0) q = trans[(size_t)q * 6 + l]; }
            if (q < 0) continue;
            std::fill(R.begin(), R.end(), 0ULL); std::vector<int> st; R[q >> 6] |= 1ULL << (q & 63); st.push_back(q);
            while (!st.empty()) { int x = st.back(); st.pop_back(); for (int l = 0; l < 6; l++) { int y = trans[(size_t)x * 6 + l]; if (y >= 0 && !((R[y >> 6] >> (y & 63)) & 1ULL)) { R[y >> 6] |= 1ULL << (y & 63); st.push_back(y); } } }
            for (int sc = 0; sc < nsw; sc++) {
                if (!sig_ok[sc]) continue;
                int c2 = sc; std::vector<int> sg(LS); for (int i = LS - 1; i >= 0; i--) { sg[i] = c2 % 6; c2 /= 6; }
                { int prev = sg[LS - 1], cur = u[0]; int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; if (!(g <= hp && hp <= g + h)) continue; }
                npairs++;
                // the factor sigma u must be block-free (no three adjacent right-movers with the same h)
                { std::vector<int> f(sg); f.insert(f.end(), u.begin(), u.end()); bool blk = false;
                  for (size_t i = 0; i + 2 < f.size(); i++) if (f[i + 1] % 3 == 0 && f[i + 2] % 3 == 0 && f[i] / 3 == f[i + 1] / 3 && f[i + 1] / 3 == f[i + 2] / 3) blk = true;
                  if (blk) continue; }
                bool viol = false; for (size_t i = 0; i < W64 && !viol; i++) if (R[i] & bad[sc][i]) viol = true;
                if (!viol) { bool nonvac = false; for (size_t i = 0; i < W64 && !nonvac; i++) if (R[i] & goodset[sc][i]) nonvac = true; if (!nonvac) viol = true; }
                if (!viol) { nuniv++; if (fo) { for (int l : sg) fprintf(fo, "%d", l); for (int l : u) fprintf(fo, "%d", l); fprintf(fo, "\n"); } }
            }
        }
        if (fo) fclose(fo);
        printf("full alphabet, seams (last %d | first %d): %lld candidates, %lld universal\n", LS, LU, npairs, nuniv);
    }
    if (argc > 6) {
        // Exhaustive check on rings: all cyclic tight block-free words with RA right-movers, even sum of h and
        // 3 | sum of g.  A ring is certified if the automaton accepts it from some origin.
        int RA = atoi(argv[6]); int showmax = argc > 7 ? atoi(argv[7]) : 20;
        int BAL = argc > 9 ? atoi(argv[9]) : 0;      // 1: only rings with as many left-movers as right-movers
        int GONLY = argc > 10 ? atoi(argv[10]) : -1;  // >= 0: only letters with this gap
        std::unordered_map<std::string, long long> seamfail, seamall;
        std::vector<int> w(RA, 0); long long total = 0, cert = 0, shown = 0; std::vector<long long> orig_hist(RA + 1, 0);
        int GO2 = argc > 10 ? atoi(argv[10]) : -1;
        if (GO2 >= 0) for (int i = 0; i < RA; i++) w[i] = GO2;
        std::unordered_map<std::string, char> seenring;
        while (true) {
            // cyclic validity
            bool ok = true; int sh = 0, sg = 0;
            for (int i = 0; i < RA && ok; i++) {
                int cur = w[i], prev = w[(i + RA - 1) % RA];       // reading order: prev is read before cur (prev is on the right)
                int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1;
                if (!(g <= hp && hp <= g + h)) ok = false;
                sh += h; sg += g;
            }
            if (ok && (sh % 2 || (sg % 3 && GONLY < 0))) ok = false;
            if (ok && GONLY >= 0 && RA % 3) ok = false;
            if (ok && BAL && sg != RA) ok = false;
            if (ok && GONLY >= 0) for (int i = 0; i < RA; i++) if (w[i] % 3 != GONLY) ok = false;
            if (ok) {
                // block-free: no three consecutive (cyclically) right-movers adjacent with the same h
                for (int i = 0; i < RA && ok; i++) { int a0 = w[i], a1 = w[(i + 1) % RA], a2 = w[(i + 2) % RA]; if (a1 % 3 == 0 && a2 % 3 == 0 && a0 / 3 == a1 / 3 && a1 / 3 == a2 / 3) ok = false; }
            }
            if (ok) {
                // canonical rotation only
                bool canon = true;
                for (int r = 1; r < RA && canon; r++) { for (int i = 0; i < RA; i++) { int a0 = w[i], a1 = w[(i + r) % RA]; if (a1 < a0) { canon = false; break; } if (a1 > a0) break; } }
                if (canon) {
                    total++; int norig = 0;
                    for (int r = 0; r < RA; r++) {
                        int y = 0; for (int i = 0; i < RA && y >= 0; i++) y = trans[(size_t)y * 6 + w[(i + r) % RA]];
                        if (y >= 0 && subfin[ds[y].sub]) norig++;
                        {
                            // seam statistics: the last three letters read and the first two
                            std::string k;
                            for (int i = RA - 3; i < RA; i++) { int l = w[(i + r) % RA]; k += std::to_string(l / 3 + 1) + ";" + std::to_string(l % 3) + " "; }
                            k += "| ";
                            for (int i = 0; i < 2; i++) { int l = w[(i + r) % RA]; k += std::to_string(l / 3 + 1) + ";" + std::to_string(l % 3) + " "; }
                            seamall[k]++; if (!(y >= 0 && subfin[ds[y].sub])) seamfail[k]++;
                        }
                    }
                    orig_hist[norig]++;
                    if (norig > 0) cert++;
                    else if (shown < showmax) { shown++; printf("   no origin:"); for (int i = 0; i < RA; i++) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3); printf("\n"); }
                }
            }
            int i = RA - 1;
            if (GO2 < 0) { while (i >= 0 && w[i] == 5) { w[i] = 0; i--; } if (i < 0) break; w[i]++; }
            else { while (i >= 0 && w[i] == 3 + GO2) { w[i] = GO2; i--; } if (i < 0) break; w[i] = 3 + GO2; }
        }
        printf("rings with %d right-movers (tight, block-free, even sum of h, 3 | b): %lld, certified by one lap: %lld, not: %lld\n", RA, total, cert, total - cert);
        {
            long long nf = 0, na = 0; for (auto &kv : seamall) na += kv.second; for (auto &kv : seamfail) nf += kv.second;
            printf("failing origins %lld of %lld; seams (last three letters read | first two) that never fail: ", nf, na);
            long long good = 0, goodocc = 0; for (auto &kv : seamall) if (!seamfail.count(kv.first)) { good++; goodocc += kv.second; }
            printf("%lld of %zu seam patterns, covering %lld origins\n", good, seamall.size(), goodocc);
            std::vector<std::pair<long long, std::string> > v; for (auto &kv : seamfail) v.push_back(std::make_pair(kv.second, kv.first));
            std::sort(v.rbegin(), v.rend());
            for (size_t i = 0; i < v.size() && i < 25; i++) printf("   fails %lld / %lld : %s\n", v[i].first, seamall[v[i].second], v[i].second.c_str());
        }
        printf("number of accepted origins -> rings:"); for (int k = 0; k <= RA; k++) if (orig_hist[k]) printf(" %d:%lld", k, orig_hist[k]); printf("\n");
    }
    printf("new states by word length (even-parity states that cannot be finished in brackets):\n");
    for (int l = 1; l < 64; l++) if (perlen[l]) printf("  %d: %lld [%lld]\n", l, perlen[l], badlen[l]);
    return 0;
}
