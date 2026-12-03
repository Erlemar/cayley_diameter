// Two laps with a gadget at the origin, for tight ring words: exact automaton and universal seams.
//
// Letters: index (h-1)*3+g, h in {1,2}, g in {0,1,2}; consecutive letters tight (g <= h_prev <= g + h) and
// block-free.  The word is read going LEFT from the origin.
//
// Lap 1 (the gadget): only the first K1 right-movers act (window K1, no store at the start, at most J1 jumps
// each).  They may leave with any need, and a pair may leave with a return owed.  Triples they create are stored
// and carried once round the ring by hops of all other right-movers, so that lap 2 starts with them at the
// origin.  Left-movers left behind by the gadget (fewer than three) stay in the gap of right-mover K1+1.
// Lap 2: the model of lapfam.cpp (window K, store at most MCAP, at most JMAX jumps of a right-mover in this lap,
// list of at most LMAX tokens).  The first K1 right-movers enter as the gadget left them.
// Accept: all letters read, all needs 0, and (store >= 1 or three left-movers together).
//
// The program builds the deterministic automaton (one start state per word of K1 letters), finds the universal
// seams (sigma | u) with |u| = K1 .. LUmax and |sigma| = 1 .. LSmax, and writes them as words "sigma u".
// usage: lap2gen K MCAP JMAX K1 J1 LUmax LSmax outfile [LMAX=16]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <set>
#include <algorithm>
static int KWIN, MCAP, JMAX, K1, J1, LMAX = 16;
typedef std::string Cfg;                 // tokens ..., last byte = m
// right-mover token: 1 + nu + 3 * age + 12 * jumps   (age 0..3)
static inline int tnu(unsigned char t) { return (t - 1) % 3; }
static inline int tage(unsigned char t) { return ((t - 1) / 3) % 4; }
static inline int tjc(unsigned char t) { return (t - 1) / 12; }
static inline unsigned char mk(int nu, int age, int jc) { return (unsigned char)(1 + nu + 3 * age + 12 * jc); }
static bool renum(Cfg &c) {
    int len = (int)c.size() - 1;
    if (len > LMAX) return false;
    std::vector<int> ages; for (int i = 0; i < len; i++) if (c[i]) ages.push_back(tage((unsigned char)c[i]));
    std::sort(ages.begin(), ages.end());
    for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)c[i]; if (t) { int r = (int)(std::find(ages.begin(), ages.end(), tage(t)) - ages.begin()); c[i] = (char)mk(tnu(t), r, tjc(t)); } }
    return true;
}
static bool accepting(const Cfg &c) {
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    int run = 0; bool pk = m >= 1;
    for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)c[i]; if (!t) { run++; if (run >= 3) pk = true; } else { if (tnu(t)) return false; run = 0; } }
    return pk;
}
// jumps and stores (common to both laps); jmax = bound on the jump counter
static void jump_store(const Cfg &c, int jmax, std::vector<Cfg> &out) {
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    for (int p = 0; p + 3 < len; p++) {
        unsigned char x = (unsigned char)c[p]; if (!x) continue;
        if (tjc(x) >= jmax) continue;
        int larger = 0, which = -1;
        for (int i = 1; i <= 3; i++) { unsigned char u = (unsigned char)c[p + i]; if (u && tage(u) < tage(x)) { larger++; which = i; } }
        if (larger >= 2) continue;
        unsigned char w1 = (unsigned char)c[p + 1], w2 = (unsigned char)c[p + 2], w3 = (unsigned char)c[p + 3]; int nx = tnu(x);
        if (larger == 1) {
            unsigned char u = (unsigned char)c[p + which];
            if (tnu(x) == 0 || tnu(u) == 0) continue;
            unsigned char u2 = mk(tnu(u) - 1, tage(u), tjc(u)); nx--;
            if (which == 1) w1 = u2; else if (which == 2) w2 = u2; else w3 = u2;
        }
        Cfg d = c; d[p] = (char)w1; d[p + 1] = (char)w2; d[p + 2] = (char)w3; d[p + 3] = (char)mk(nx, tage(x), tjc(x) + 1);
        if (renum(d)) out.push_back(d);
    }
    if (m < MCAP) {
        int i = 0;
        while (i < len) {
            if (c[i]) { i++; continue; }
            int j = i; while (j < len && c[j] == 0) j++;
            if (j - i >= 3) {
                Cfg d = c; bool ok = true;
                for (int q = 0; q < i && ok; q++) { unsigned char t = (unsigned char)d[q]; if (t) { if (tjc(t) >= jmax) ok = false; else d[q] = (char)mk(tnu(t), tage(t), tjc(t) + 1); } }
                if (ok) { d.erase(i, 3); d[d.size() - 1] = (char)(m + 1); if (renum(d)) out.push_back(d); }
            }
            i = j;
        }
    }
}
// lap 2 moves: jumps, stores, and retiring with need 0
static void moves2(const Cfg &c, std::vector<Cfg> &out) {
    jump_store(c, JMAX, out);
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    std::vector<int> pos; for (int i = 0; i < len; i++) if (c[i]) pos.push_back(i);
    int nact = (int)pos.size();
    if (nact > 0) {
        int last = pos[nact - 1];
        if (tage((unsigned char)c[last]) == 0 && tnu((unsigned char)c[last]) == 0) { Cfg d = c.substr(0, last); d.push_back((char)m); if (renum(d)) out.push_back(d); }
        if (nact >= 2) {
            int x = pos[nact - 2];
            if (tage((unsigned char)c[x]) == 0 && tage((unsigned char)c[last]) == 1 && tnu((unsigned char)c[x]) == 0 && tnu((unsigned char)c[last]) == 0) { Cfg d = c.substr(0, x); d.push_back((char)m); if (renum(d)) out.push_back(d); }
        }
    }
}
// a right-mover enters lap 2: need nu, gap g, jc0 jumps already counted; older = it is older than the newest one present
static bool add2(const Cfg &c, int nu, int g, int j, int jc0, bool older, Cfg &d) {
    int len = (int)c.size() - 1; int m = (unsigned char)c[len];
    int nact = 0; for (int i = 0; i < len; i++) if (c[i]) nact++;
    if (nact >= KWIN || j > m) return false;
    if (jc0 + (m - j) > JMAX) return false;
    std::string body = c.substr(0, len);
    int age = nact;
    if (older) {
        if (nact == 0) return false;
        for (size_t i = 0; i < body.size(); i++) { unsigned char t = (unsigned char)body[i]; if (t && tage(t) == nact - 1) body[i] = (char)mk(tnu(t), nact, tjc(t)); }
        age = nact - 1;
    }
    d.clear(); d.push_back((char)mk(nu, age, jc0 + (m - j)));
    for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
    d.append(body); d.push_back((char)(m - j));
    return renum(d);
}
static std::unordered_map<std::string, int> cfg_id; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > jsucc; static std::vector<char> jdone;
static int get_id(const Cfg &c) {
    auto it = cfg_id.find(c); if (it != cfg_id.end()) return it->second;
    int id = (int)cfgs.size(); cfg_id[c] = id; cfgs.push_back(c); jsucc.emplace_back(); jdone.push_back(0);
    return id;
}
static void ensure(int x) {
    if (jdone[x]) return;
    jdone[x] = 1;
    std::vector<Cfg> out; Cfg cx = cfgs[x]; moves2(cx, out);
    std::vector<int> js; for (auto &d : out) js.push_back(get_id(d));
    std::sort(js.begin(), js.end()); js.erase(std::unique(js.begin(), js.end()), js.end());
    jsucc[x] = js;
}
static void close_set(std::vector<int> &v) {
    std::set<int> seen(v.begin(), v.end()); std::vector<int> st(v.begin(), v.end());
    while (!st.empty()) { int x = st.back(); st.pop_back(); ensure(x); std::vector<int> js = jsucc[x]; for (int y : js) if (seen.insert(y).second) st.push_back(y); }
    v.assign(seen.begin(), seen.end());
}
static inline int step(int lasth, int r, int h, int g) {
    if (lasth == 0) return 1;
    if (!(g <= lasth && lasth <= g + h)) return 0;
    if (g == 0 && h == lasth) { if (r >= 2) return 0; return r + 1; }
    return 1;
}
// ---- lap 1 on a prefix: all outcomes.  An outcome is a string: for every gadget right-mover in the order of
// leaving (right to left): nu, gap, f, jc; then a0 (left-movers left behind), m.
struct G1 { int nread; Cfg c; std::string em; };
static void lap1(const std::vector<int> &p, std::set<std::string> &outs) {
    std::vector<G1> stack; std::set<std::string> seen;
    G1 s0; s0.nread = 0; s0.c.push_back((char)0); stack.push_back(s0);
    while (!stack.empty()) {
        G1 s = stack.back(); stack.pop_back();
        std::string key; key.push_back((char)s.nread); key += s.c; key.push_back((char)255); key += s.em;
        if (!seen.insert(key).second) continue;
        int len = (int)s.c.size() - 1; int m = (unsigned char)s.c[len];
        std::vector<int> pos; for (int i = 0; i < len; i++) if (s.c[i]) pos.push_back(i);
        int nact = (int)pos.size();
        if (s.nread == K1 && nact == 0) {
            // the left-movers that remain: whole triples may go to the store for free
            for (int extra = 0; extra <= len / 3 && m + extra <= MCAP; extra++) {
                std::string o = s.em; o.push_back((char)(len - 3 * extra)); o.push_back((char)(m + extra)); outs.insert(o);
            }
            continue;
        }
        // jumps and stores
        { std::vector<Cfg> out; jump_store(s.c, J1, out); for (auto &d : out) { G1 t = s; t.c = d; stack.push_back(t); } }
        // retire (any need)
        if (nact > 0) {
            int last = pos[nact - 1];
            if (tage((unsigned char)s.c[last]) == 0) {
                G1 t = s; int room = len - 1 - last; unsigned char x = (unsigned char)s.c[last];
                t.em.push_back((char)tnu(x)); t.em.push_back((char)room); t.em.push_back((char)0); t.em.push_back((char)tjc(x));
                t.c = s.c.substr(0, last); t.c.push_back((char)m); if (renum(t.c)) stack.push_back(t);
            }
            if (nact >= 2) {
                int x = pos[nact - 2];
                if (tage((unsigned char)s.c[x]) == 0 && tage((unsigned char)s.c[last]) == 1) {
                    bool clean = true; for (int q = x + 1; q < last; q++) if (s.c[q]) clean = false;
                    if (clean) {
                        G1 t = s; int room = len - 1 - last; int between = last - x - 1;
                        unsigned char y = (unsigned char)s.c[last], xx = (unsigned char)s.c[x];
                        t.em.push_back((char)tnu(y)); t.em.push_back((char)room); t.em.push_back((char)1); t.em.push_back((char)tjc(y));
                        t.em.push_back((char)tnu(xx)); t.em.push_back((char)between); t.em.push_back((char)0); t.em.push_back((char)tjc(xx));
                        t.c = s.c.substr(0, x); t.c.push_back((char)m); if (renum(t.c)) stack.push_back(t);
                    }
                }
            }
        }
        // add the next gadget right-mover (window K1, so always room), with j stored triples in its gap
        if (s.nread < K1) {
            int letter = p[s.nread]; int h = letter / 3 + 1, g = letter % 3;
            for (int j = 0; j <= m; j++) {
                if (m - j > J1) continue;
                G1 t = s; std::string body = s.c.substr(0, len);
                Cfg d; d.push_back((char)mk(h, nact, m - j));
                for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
                d.append(body); d.push_back((char)(m - j));
                if (!renum(d)) continue;
                t.c = d; t.nread++; stack.push_back(t);
            }
        }
    }
}
int main(int argc, char **argv) {
    KWIN = atoi(argv[1]); MCAP = atoi(argv[2]); JMAX = atoi(argv[3]); K1 = atoi(argv[4]); J1 = atoi(argv[5]);
    int LUmax = atoi(argv[6]), LSmax = atoi(argv[7]); const char *outfile = argv[8];
    if (argc > 9) LMAX = atoi(argv[9]);
    // deterministic automaton
    std::unordered_map<std::string, int> subset_id; std::vector<std::vector<int> > subsets;
    auto get_subset = [&](std::vector<int> &v) {
        std::string key((const char *)v.data(), v.size() * sizeof(int));
        auto it = subset_id.find(key); if (it != subset_id.end()) return it->second;
        int id = (int)subsets.size(); subset_id[key] = id; subsets.push_back(v);
        return id;
    };
    struct D { int sub, lasth, r, par; };
    std::vector<D> ds; std::unordered_map<long long, int> dmap; std::vector<int> trans;
    auto dkey = [&](int sub, int lasth, int r, int par) { return (((long long)sub * 3 + lasth) * 3 + r) * 2 + par; };
    auto get_state = [&](int sub, int lasth, int r, int par) {
        long long k = dkey(sub, lasth, r, par); auto it = dmap.find(k); if (it != dmap.end()) return it->second;
        int id = (int)ds.size(); dmap[k] = id; ds.push_back({sub, lasth, r, par}); return id;
    };
    // start states: one per tight block-free word of K1 letters
    std::unordered_map<std::string, int> start_of; size_t nout_total = 0;
    {
        std::vector<int> p(K1, 0);
        while (true) {
            bool ok = true; int lasth = 0, r = 0, par = 0;
            for (int i = 0; i < K1 && ok; i++) { int h = p[i] / 3 + 1, g = p[i] % 3; int r2 = step(lasth, r, h, g); if (!r2) ok = false; lasth = h; r = r2; par ^= (h & 1); }
            if (ok) {
                std::set<std::string> outs; lap1(p, outs); nout_total += outs.size();
                std::vector<int> all;
                for (const std::string &o : outs) {
                    int ncar = ((int)o.size() - 2) / 4; int a0 = (unsigned char)o[o.size() - 2], m = (unsigned char)o[o.size() - 1];
                    // lap 2: the gadget right-movers enter one after the other, with moves in between
                    std::vector<int> cur; { Cfg st; st.push_back((char)m); cur.push_back(get_id(st)); }
                    bool prevf = false;
                    for (int k = 0; k < ncar; k++) {
                        int nu = (unsigned char)o[4 * k], gap = (unsigned char)o[4 * k + 1], f = (unsigned char)o[4 * k + 2], jc1 = (unsigned char)o[4 * k + 3];
                        (void)jc1;
                        close_set(cur);
                        std::vector<int> nx;
                        for (int x : cur) for (int j = 0; j <= MCAP; j++) { Cfg d; Cfg cx = cfgs[x]; if (add2(cx, nu, gap, j, 0, prevf, d)) nx.push_back(get_id(d)); }
                        std::sort(nx.begin(), nx.end()); nx.erase(std::unique(nx.begin(), nx.end()), nx.end());
                        cur.swap(nx); prevf = (f != 0);
                        // a right-mover that owes a return must be followed at once by its partner: no moves in between
                        // would be wrong to forbid; moves are allowed (close_set at the top of the loop)
                    }
                    // the left-movers left behind by the gadget stand on the left of the list
                    std::vector<int> nx;
                    for (int x : cur) { Cfg cx = cfgs[x]; Cfg d = std::string(a0, (char)0) + cx; if (renum(d)) nx.push_back(get_id(d)); }
                    all.insert(all.end(), nx.begin(), nx.end());
                }
                std::sort(all.begin(), all.end()); all.erase(std::unique(all.begin(), all.end()), all.end());
                int sub = get_subset(all);
                std::string key; for (int l : p) key.push_back((char)(48 + l));
                start_of[key] = get_state(sub, lasth, r, par);
            }
            int i = K1 - 1; while (i >= 0 && p[i] == 5) { p[i] = 0; i--; }
            if (i < 0) break;
            p[i]++;
        }
    }
    printf("gadget: %zu words of %d letters, %zu outcomes of lap 1 in all\n", start_of.size(), K1, nout_total); fflush(stdout);
    size_t maxsub = 0;
    for (size_t head = 0; head < ds.size(); head++) {
        D d = ds[head];
        if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
        std::vector<int> cl = subsets[d.sub]; close_set(cl);
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3;
            int r2 = step(d.lasth, d.r, h, g); if (!r2) continue;
            std::vector<int> ns;
            for (int x : cl) for (int j = 0; j <= MCAP; j++) { Cfg dd; Cfg cx = cfgs[x]; if (add2(cx, h, g, j, 0, false, dd)) ns.push_back(get_id(dd)); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            if (ns.size() > maxsub) maxsub = ns.size();
            int sub = get_subset(ns); int par = (d.par + h) & 1;
            int t = get_state(sub, h, r2, par);
            if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
            trans[head * 6 + letter] = t;
        }
    }
    size_t nd = ds.size(); trans.resize(nd * 6, -1);
    for (size_t x = 0; x < cfgs.size(); x++) ensure((int)x);
    std::vector<char> canfin(cfgs.size(), 0);
    {
        std::vector<std::vector<int> > pred(cfgs.size());
        for (size_t x = 0; x < cfgs.size(); x++) for (int y : jsucc[x]) pred[y].push_back((int)x);
        std::vector<int> st; for (size_t x = 0; x < cfgs.size(); x++) if (accepting(cfgs[x])) { canfin[x] = 1; st.push_back((int)x); }
        while (!st.empty()) { int x = st.back(); st.pop_back(); for (int y : pred[x]) if (!canfin[y]) { canfin[y] = 1; st.push_back(y); } }
    }
    std::vector<char> acc(nd, 0);
    for (size_t x = 0; x < nd; x++) if (ds[x].par == 0) for (int c : subsets[ds[x].sub]) if (canfin[c]) { acc[x] = 1; break; }
    printf("K=%d MCAP=%d JMAX=%d K1=%d J1=%d: configurations %zu, deterministic states %zu, largest subset %zu\n", KWIN, MCAP, JMAX, K1, J1, cfgs.size(), nd, maxsub); fflush(stdout);
    // universal seams: u = K1 .. LUmax letters, sigma = 1 .. LSmax letters
    FILE *fo = fopen(outfile, "w");
    for (int LU = K1; LU <= LUmax; LU++) for (int LS = 1; LS <= LSmax; LS++) {
        long long nuniv = 0, ncand = 0;
        std::vector<int> ui(LU, 0);
        while (true) {
            std::string key; for (int i = 0; i < K1; i++) key.push_back((char)(48 + ui[i]));
            auto it = start_of.find(key);
            int q = it == start_of.end() ? -1 : it->second;
            for (int i = K1; i < LU && q >= 0; i++) q = trans[(size_t)q * 6 + ui[i]];
            if (q >= 0) {
                std::vector<char> R(nd, 0); std::vector<int> st; R[q] = 1; st.push_back(q);
                while (!st.empty()) { int x = st.back(); st.pop_back(); for (int l = 0; l < 6; l++) { int y = trans[(size_t)x * 6 + l]; if (y >= 0 && !R[y]) { R[y] = 1; st.push_back(y); } } }
                std::vector<int> si(LS, 0);
                while (true) {
                    std::vector<int> f; for (int i = 0; i < LS; i++) f.push_back(si[i]); for (int i = 0; i < LU; i++) f.push_back(ui[i]);
                    bool okf = true;
                    for (size_t i = 0; i + 1 < f.size() && okf; i++) { int cur = f[i + 1], prev = f[i]; int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; if (!(g <= hp && hp <= g + h)) okf = false; }
                    for (size_t i = 0; i + 2 < f.size() && okf; i++) if (f[i + 1] % 3 == 0 && f[i + 2] % 3 == 0 && f[i] / 3 == f[i + 1] / 3 && f[i + 1] / 3 == f[i + 2] / 3) okf = false;
                    if (okf) {
                        long long app = 0, viol = 0;
                        for (size_t x = 0; x < nd; x++) if (R[x]) {
                            int y = (int)x; for (int i = 0; i < LS && y >= 0; i++) y = trans[(size_t)y * 6 + si[i]];
                            if (y < 0 || ds[y].par != 0) continue;
                            app++; if (!acc[y]) viol++;
                        }
                        if (app > 0) { ncand++; if (viol == 0) { nuniv++; if (fo) { for (int l : f) fprintf(fo, "%d", l); fprintf(fo, " %d\n", LS); } } }
                    }
                    int i = LS - 1; while (i >= 0 && si[i] == 5) { si[i] = 0; i--; }
                    if (i < 0) break;
                    si[i]++;
                }
            }
            int i = LU - 1; while (i >= 0 && ui[i] == 5) { ui[i] = 0; i--; }
            if (i < 0) break;
            ui[i]++;
        }
        printf("seams (last %d | first %d): %lld universal of %lld\n", LS, LU, nuniv, ncand); fflush(stdout);
    }
    if (fo) fclose(fo);
    return 0;
}
