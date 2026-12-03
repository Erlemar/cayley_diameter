// One lap with a loan, as an exact automaton over the tight alphabet: universal seams and ring scans.
//
// Letters: index (h-1)*3+g, h in {1,2}, g in {0,1,2}; consecutive letters tight (g <= h_prev <= g + h) and
// block-free.  A ring is read going left from an origin (the order of the lap).
//
// Main model (TILING_MODEL.md, sections 19-21): list of tokens (left-mover | right-mover with a need state, an
// age and the number of jumps made), m <= MCAP stored triples, a flag "a packet was left behind".
//   ADD     the next right-mover enters on the left with its gap plus 3j stored left-movers; it hops over the
//           other m - j triples (window of at most K right-movers)
//   JUMP    perfect (no older right-mover among the next three tokens) or type (a) (exactly one older, both
//           needy, both needs - 1)
//   STORE   three left-movers together go to the store; right-movers on their left hop once
//   DROP    the rightmost right-mover leaves the list, with the left-movers behind it, when its need is 0
//   DROP2   the two rightmost right-movers leave together when both entered with need 1, were never in a jump
//           of type (a) and stand in natural order (a deferred pair, sorted by the final sweep, Lemma 18)
// No right-mover makes more than JMAX jumps.  Accept: all needs 0 and a packet (stored, in the list, left behind).
//
// Loan (gadget): the first k0 <= KG right-movers of the lap are treated first, with the same moves, but they may
// be dropped with a need; after a needy drop the next gadget right-mover enters only when the list holds no
// right-mover.  When all k0 are dropped, the list holds rho left-movers and the store m triples: the lap goes on
// with them.  The dropped string X stays at the wall.  After the last letter, when the list holds no right-mover
// and t left-movers stand in the list and the store, the part of X from its leftmost needy right-mover on must
// be able to finish with these t left-movers alone (they stand right behind it in the ring).
//
// usage: lapxdfa3 K MCAP JMAX LUmax LSmax outfile [LMAX=16] [KG=5] [scan_a=0] [scan_b=-1] [maxprint=0] [dumpfile] [DEFER=1] [BMOD=0] [BLOCKS=0]
//   BMOD = b modulo 3: the need of a right-mover that skips h left-movers is (h - b) modulo 3
//   writes the universal seams (sigma | u), |u| = 3..LUmax, |sigma| = 1..LSmax, that contain no shorter one, as
//   lines "<digits of sigma u> <LS>".  KG = 0: no loan.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
static int KWIN = 3, MCAP = 2, JMAX = 3, LMAX = 16, DEFER = 1, KG = 5, TMAX = 12, BMOD = 0;
// need of a right-mover that skips h left-movers when b = BMOD modulo 3: its code is b - h
static inline int need_of(int h) { return ((h - BMOD) % 3 + 3) % 3; }
static inline int nu_of(int h) { int nd = need_of(h); return nd == 1 ? 3 : nd; }
static int ALLOWBLK = 0;      // 1: three adjacent right-movers with the same skip are allowed
typedef std::string Cfg;                 // tokens ..., last byte = m | pk << 3
// right-mover token: 1 + nu + 4 * age + 12 * jumps; nu = 0, 1, 2: need; nu = 3: need 1 and never in a jump of type (a)
static inline int tnu(unsigned char t) { return (t - 1) % 4; }
static inline int tneed(unsigned char t) { int v = (t - 1) % 4; return v == 3 ? 1 : v; }
static inline int tage(unsigned char t) { return ((t - 1) / 4) % 3; }
static inline int tjc(unsigned char t) { return (t - 1) / 12; }
static inline unsigned char mk(int nu, int age, int jc) { return (unsigned char)(1 + nu + 4 * age + 12 * jc); }
static inline int mof(unsigned char b) { return b & 7; }
static inline int pkof(unsigned char b) { return (b >> 3) & 1; }
static void jump_store_raw(const std::string &c, int m, std::vector<std::pair<std::string, int> > &out) {
    int len = (int)c.size();
    for (int p = 0; p + 3 < len; p++) {
        unsigned char x = (unsigned char)c[p]; if (!x) continue;
        if (tjc(x) >= JMAX) continue;
        int larger = 0, which = -1;
        for (int i = 1; i <= 3; i++) { unsigned char u = (unsigned char)c[p + i]; if (u && tage(u) < tage(x)) { larger++; which = i; } }
        if (larger >= 2) continue;
        unsigned char w[4]; w[1] = (unsigned char)c[p + 1]; w[2] = (unsigned char)c[p + 2]; w[3] = (unsigned char)c[p + 3]; int nx = tnu(x);
        if (larger == 1) {
            unsigned char u = w[which];
            if (tneed(x) == 0 || tneed(u) == 0) continue;
            w[which] = mk(tneed(u) - 1, tage(u), tjc(u)); nx = tneed(x) - 1;
        }
        std::string d = c; d[p] = (char)w[1]; d[p + 1] = (char)w[2]; d[p + 2] = (char)w[3]; d[p + 3] = (char)mk(nx, tage(x), tjc(x) + 1);
        out.push_back(std::make_pair(d, m));
    }
    if (m < MCAP) {
        int i = 0;
        while (i < len) {
            if (c[i]) { i++; continue; }
            int j = i; while (j < len && c[j] == 0) j++;
            if (j - i >= 3) {
                std::string d = c; bool ok = true;
                for (int q = 0; q < i && ok; q++) { unsigned char t = (unsigned char)d[q]; if (t) { if (tjc(t) >= JMAX) ok = false; else d[q] = (char)mk(tnu(t), tage(t), tjc(t) + 1); } }
                if (ok) { d.erase(i, 3); out.push_back(std::make_pair(d, m + 1)); }
            }
            i = j;
        }
    }
}
static bool normalize(Cfg &c) {
    int len = (int)c.size() - 1;
    if (len > LMAX) return false;
    int ages[3], na = 0;
    for (int i = 0; i < len; i++) if (c[i]) { if (na >= 3) return false; ages[na++] = tage((unsigned char)c[i]); }
    std::sort(ages, ages + na);
    for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)c[i]; if (t) { int r = (int)(std::find(ages, ages + na, tage(t)) - ages); c[i] = (char)mk(tnu(t), r, tjc(t)); } }
    return true;
}
static bool accepting(const Cfg &c) {
    int len = (int)c.size() - 1; int m = mof((unsigned char)c[len]);
    int run = 0; bool pk = m >= 1 || pkof((unsigned char)c[len]);
    for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)c[i]; if (!t) { run++; if (run >= 3) pk = true; } else { if (tneed(t)) return false; run = 0; } }
    return pk;
}
static void moves(const Cfg &c, std::vector<Cfg> &out) {
    int len = (int)c.size() - 1; int m = mof((unsigned char)c[len]); int pk0 = pkof((unsigned char)c[len]);
    std::vector<std::pair<std::string, int> > raw; jump_store_raw(c.substr(0, len), m, raw);
    for (auto &pr : raw) { Cfg d = pr.first; d.push_back((char)(pr.second | (pk0 << 3))); if (normalize(d)) out.push_back(d); }
    int last = -1, prev = -1; for (int i = 0; i < len; i++) if (c[i]) { prev = last; last = i; }
    if (last >= 0 && tneed((unsigned char)c[last]) == 0) {
        int tail = len - 1 - last; int pk1 = pk0 | (tail >= 3 ? 1 : 0);
        Cfg d = c.substr(0, last); d.push_back((char)(m | (pk1 << 3))); if (normalize(d)) out.push_back(d);
    }
    if (DEFER && prev >= 0 && tnu((unsigned char)c[last]) == 3 && tnu((unsigned char)c[prev]) == 3 && tage((unsigned char)c[prev]) > tage((unsigned char)c[last])) {
        int tail = len - 1 - last, between = last - prev - 1; int pk1 = pk0 | ((tail >= 3 || between >= 3) ? 1 : 0);
        Cfg d = c.substr(0, prev); d.push_back((char)(m | (pk1 << 3))); if (normalize(d)) out.push_back(d);
    }
}
static bool add_tok(const Cfg &c, int nu, int g, int j, int jc0, Cfg &d) {
    int len = (int)c.size() - 1; int m = mof((unsigned char)c[len]); int pk0 = pkof((unsigned char)c[len]);
    int nact = 0; for (int i = 0; i < len; i++) if (c[i]) nact++;
    if (nact >= KWIN || j > m) return false;
    if (jc0 + (m - j) > JMAX) return false;
    d.clear(); d.push_back((char)mk(nu, nact, jc0 + (m - j)));
    for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
    d.append(c, 0, len); d.push_back((char)((m - j) | (pk0 << 3)));
    return normalize(d);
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
    std::vector<Cfg> out; Cfg cx = cfgs[x]; moves(cx, out);
    std::vector<int> js; for (auto &d : out) js.push_back(get_id(d));
    std::sort(js.begin(), js.end()); js.erase(std::unique(js.begin(), js.end()), js.end());
    jsucc[x] = js;
}
static inline int step(int lasth, int r, int h, int g) {
    if (lasth == 0) return 1;
    if (!(g <= lasth && lasth <= g + h)) return 0;
    if (g == 0 && h == lasth) { if (r >= 2) return ALLOWBLK ? 2 : 0; return r + 1; }
    return 1;
}
// ---- gadget tokens (their own coding, up to 15 right-movers): 0 = left-mover; 1 + need + 3 * idx + 48 * jumps
typedef std::vector<int> GL;
static inline int gneed(int t) { return (t - 1) % 3; }
static inline int gidx(int t) { return ((t - 1) / 3) % 16; }
static inline int gjc(int t) { return (t - 1) / 48; }
static inline int gmk(int need, int idx, int jc) { return 1 + need + 3 * idx + 48 * jc; }
static void gjumps(const GL &c, std::vector<GL> &out) {
    int len = (int)c.size();
    for (int p = 0; p + 3 < len; p++) {
        int x = c[p]; if (!x) continue;
        if (gjc(x) >= JMAX) continue;
        int larger = 0, which = -1;
        for (int i = 1; i <= 3; i++) { int u = c[p + i]; if (u && gidx(u) < gidx(x)) { larger++; which = i; } }
        if (larger >= 2) continue;
        int w[4]; w[1] = c[p + 1]; w[2] = c[p + 2]; w[3] = c[p + 3]; int nx = gneed(x);
        if (larger == 1) { int u = w[which]; if (gneed(x) == 0 || gneed(u) == 0) continue; w[which] = gmk(gneed(u) - 1, gidx(u), gjc(u)); nx--; }
        GL d = c; d[p] = w[1]; d[p + 1] = w[2]; d[p + 2] = w[3]; d[p + 3] = gmk(nx, gidx(x), gjc(x) + 1);
        out.push_back(d);
    }
}
static bool has3(const GL &c, int from, int to) { int run = 0; for (int i = from; i < to; i++) { if (c[i] == 0) { run++; if (run >= 3) return true; } else run = 0; } return false; }
// thresholds of a leftover X (already cut at its leftmost needy right-mover): the least number t of left-movers
// behind it with which it can finish (t0), and with which it can finish and leave a packet (t1); 99 = never
static std::map<GL, std::pair<int, int> > thr_memo;
static std::pair<int, int> thresholds(const GL &X) {
    auto it = thr_memo.find(X); if (it != thr_memo.end()) return it->second;
    int t0 = 99, t1 = 99;
    for (int t = 0; t <= TMAX && t1 == 99; t++) {
        GL start = X; for (int i = 0; i < t; i++) start.push_back(0);
        bool fin_any = false, fin_pk = false;
        std::set<std::pair<GL, int> > seen; std::vector<std::pair<GL, int> > st; st.push_back(std::make_pair(start, 0));
        while (!st.empty() && !fin_pk) {
            std::pair<GL, int> s = st.back(); st.pop_back();
            if (!seen.insert(s).second) continue;
            const GL &c = s.first; int pk = s.second;
            bool needy = false; int last = -1;
            for (int i = 0; i < (int)c.size(); i++) if (c[i]) { last = i; if (gneed(c[i])) needy = true; }
            if (!needy) { fin_any = true; if (pk || has3(c, 0, (int)c.size())) { fin_pk = true; break; } }
            std::vector<GL> out; gjumps(c, out); for (auto &d : out) st.push_back(std::make_pair(d, pk));
            if (last >= 0 && gneed(c[last]) == 0) { GL d(c.begin(), c.begin() + last); st.push_back(std::make_pair(d, pk | ((int)c.size() - 1 - last >= 3 ? 1 : 0))); }
        }
        if (fin_any && t0 == 99) t0 = t;
        if (fin_pk) t1 = t;
    }
    thr_memo[X] = std::make_pair(t0, t1);
    return thr_memo[X];
}
struct Outc { int t0, t1, rho, m, pk; bool operator<(const Outc &o) const { if (t0 != o.t0) return t0 < o.t0; if (t1 != o.t1) return t1 < o.t1; if (rho != o.rho) return rho < o.rho; if (m != o.m) return m < o.m; return pk < o.pk; } };
static void gadget(const std::vector<int> &p, std::set<Outc> &outs) {
    int k0 = (int)p.size();
    struct S { int nread; GL c; int m; GL X; };
    std::vector<S> stack; std::set<std::pair<std::pair<int, int>, std::pair<GL, GL> > > seen;
    S s0; s0.nread = 0; s0.m = 0; stack.push_back(s0);
    while (!stack.empty()) {
        S s = stack.back(); stack.pop_back();
        if (!seen.insert(std::make_pair(std::make_pair(s.nread, s.m), std::make_pair(s.c, s.X))).second) continue;
        int len = (int)s.c.size(); int last = -1, nact = 0;
        for (int i = 0; i < len; i++) if (s.c[i]) { last = i; nact++; }
        int first = -1; for (int i = 0; i < (int)s.X.size(); i++) if (s.X[i] && gneed(s.X[i])) { first = i; break; }
        if (s.nread == k0 && nact == 0) {
            if (first >= 0 && len <= 5) {
                GL cut(s.X.begin() + first, s.X.end());
                std::pair<int, int> th = thresholds(cut);
                if (th.first < 99) { Outc o; o.t0 = th.first; o.t1 = th.second; o.rho = len; o.m = s.m; o.pk = has3(s.X, 0, first) ? 1 : 0; outs.insert(o); }
            }
            continue;
        }
        // jumps
        { std::vector<GL> out; gjumps(s.c, out); for (auto &d : out) { S t = s; t.c = d; stack.push_back(t); } }
        // store: three left-movers together, right-movers on their left hop once
        if (s.m < MCAP) {
            int i = 0;
            while (i < len) {
                if (s.c[i]) { i++; continue; }
                int j = i; while (j < len && s.c[j] == 0) j++;
                if (j - i >= 3) {
                    GL d = s.c; bool ok = true;
                    for (int q = 0; q < i && ok; q++) if (d[q]) { if (gjc(d[q]) >= JMAX) ok = false; else d[q] = gmk(gneed(d[q]), gidx(d[q]), gjc(d[q]) + 1); }
                    if (ok) { d.erase(d.begin() + i, d.begin() + i + 3); S t = s; t.c = d; t.m = s.m + 1; stack.push_back(t); }
                }
                i = j;
            }
        }
        // drop the rightmost right-mover (any need), recorded
        if (last >= 0) { S t = s; GL nx(s.c.begin() + last, s.c.end()); nx.insert(nx.end(), s.X.begin(), s.X.end()); t.X = nx; t.c = GL(s.c.begin(), s.c.begin() + last); if (t.X.size() <= 30) stack.push_back(t); }
        // add the next gadget right-mover: after a needy drop only when the list holds no right-mover
        if (s.nread < k0 && nact < KWIN && !(first >= 0 && nact > 0)) {
            int letter = p[s.nread]; int h = letter / 3 + 1, g = letter % 3;
            for (int j = 0; j <= s.m; j++) {
                if (s.m - j > JMAX) continue;
                S t = s; GL d; d.push_back(gmk(need_of(h), s.nread, s.m - j));
                for (int i = 0; i < g + 3 * j; i++) d.push_back(0);
                d.insert(d.end(), s.c.begin(), s.c.end()); if ((int)d.size() > LMAX) continue;
                t.c = d; t.m = s.m - j; t.nread++; stack.push_back(t);
            }
        }
    }
}
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static inline bool block3(int a, int b, int c) { return !ALLOWBLK && b % 3 == 0 && c % 3 == 0 && a / 3 == b / 3 && b / 3 == c / 3; }
int main(int argc, char **argv) {
    KWIN = atoi(argv[1]); MCAP = atoi(argv[2]); JMAX = atoi(argv[3]);
    int LUmax = atoi(argv[4]), LSmax = atoi(argv[5]); const char *outfile = argv[6];
    if (argc > 7) LMAX = atoi(argv[7]);
    if (argc > 8) KG = atoi(argv[8]);
    int SA = argc > 9 ? atoi(argv[9]) : 0, SB = argc > 10 ? atoi(argv[10]) : -1; long long maxprint = argc > 11 ? atoll(argv[11]) : 0;
    const char *dumpfile = argc > 12 ? argv[12] : nullptr;
    if (argc > 13) DEFER = atoi(argv[13]);
    if (argc > 14) BMOD = atoi(argv[14]);
    if (argc > 15) ALLOWBLK = atoi(argv[15]);
    TMAX = 3 * MCAP + 6;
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
    auto start_state = [&](int rho, int m, int pk, int lasth, int r, int par) {
        Cfg c(rho, (char)0); c.push_back((char)(m | (pk << 3))); std::vector<int> v; v.push_back(get_id(c)); int sub = get_subset(v);
        return get_state(sub, lasth, r, par);
    };
    int q0 = start_state(0, 0, 0, 0, 0, 0);
    // ---- gadget outcomes for every word of 1..KG letters; a class is a pair of thresholds (t0, t1)
    struct Om { int cls; int q; };
    std::map<std::vector<int>, std::vector<Om> > gad;
    std::map<std::pair<int, int>, int> cls_id; std::vector<std::pair<int, int> > cls_thr;
    cls_id[std::make_pair(-1, -1)] = 0; cls_thr.push_back(std::make_pair(-1, -1));        // class 0: no loan
    if (KG > 0) {
        long long nout = 0;
        for (int k0 = 1; k0 <= KG; k0++) {
            std::vector<int> p(k0, 0);
            while (true) {
                bool ok = true; int lasth = 0, r = 0, par = 0;
                for (int i = 0; i < k0 && ok; i++) { int h = p[i] / 3 + 1, g = p[i] % 3; int r2 = step(lasth, r, h, g); if (!r2) ok = false; lasth = h; r = r2; par ^= (need_of(h) & 1); }
                if (ok) {
                    std::set<Outc> outs; gadget(p, outs);
                    std::set<std::pair<int, int> > uniq; std::vector<Om> v;
                    for (const Outc &o : outs) {
                        std::pair<int, int> th = std::make_pair(o.t0, o.t1);
                        auto it = cls_id.find(th); int cid; if (it == cls_id.end()) { cid = (int)cls_thr.size(); cls_id[th] = cid; cls_thr.push_back(th); } else cid = it->second;
                        int q = start_state(o.rho, o.m, o.pk, lasth, r, par);
                        if (uniq.insert(std::make_pair(cid, q)).second) { Om om; om.cls = cid; om.q = q; v.push_back(om); nout++; }
                    }
                    if (!v.empty()) gad[p] = v;
                }
                int i = k0 - 1; while (i >= 0 && p[i] == 5) { p[i] = 0; i--; }
                if (i < 0) break;
                p[i]++;
            }
        }
        printf("loan: %zu prefixes with a loan, %lld outcomes, %zu leftover strings, %zu classes (thresholds), %zu start states\n", gad.size(), nout, thr_memo.size(), cls_thr.size() - 1, ds.size()); fflush(stdout);
    }
    int NC = (int)cls_thr.size(); const int plain = 0;
    std::vector<int> mark; int stamp = 0; size_t maxsub = 0; unsigned long long sumsub = 0;
    // per state: largest t over the configurations without a right-mover that can be reached by moves (pk 0 / pk 1)
    std::vector<signed char> tmax0, tmax1; std::vector<char> accplain;
    std::vector<signed char> c_t0, c_t1; std::vector<char> c_fin;      // per configuration (memo)
    auto cfg_eval = [&](int x) {
        if (c_fin.size() < cfgs.size()) { c_fin.resize(cfgs.size() + 1024, 0); c_t0.resize(cfgs.size() + 1024, -1); c_t1.resize(cfgs.size() + 1024, -1); }
    };
    for (size_t head = 0; head < ds.size(); head++) {
        D d = ds[head];
        if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
        std::vector<int> cl; stamp++;
        { std::vector<int> st = subsets[d.sub];
          if (mark.size() < cfgs.size() + 16) mark.resize(cfgs.size() * 2 + 1024, -1);
          for (int x : st) mark[x] = stamp;
          while (!st.empty()) { int x = st.back(); st.pop_back(); cl.push_back(x); ensure(x); if (mark.size() < cfgs.size() + 16) mark.resize(cfgs.size() * 2 + 1024, -1);
              std::vector<int> js = jsucc[x]; for (int y : js) if (mark[y] != stamp) { mark[y] = stamp; st.push_back(y); } } }
        // summaries of the closure
        { int a0 = -1, a1 = -1; char ap = 0;
          for (int x : cl) { const Cfg &c = cfgs[x]; int len = (int)c.size() - 1; bool nor = true; for (int i = 0; i < len; i++) if (c[i]) { nor = false; break; }
              if (accepting(c)) ap = 1;
              if (nor) { int t = 3 * mof((unsigned char)c[len]) + len; if (t > 100) t = 100; if (pkof((unsigned char)c[len])) { if (t > a1) a1 = t; } else { if (t > a0) a0 = t; } } }
          tmax0.push_back((signed char)a0); tmax1.push_back((signed char)a1); accplain.push_back(ap); }
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3;
            int r2 = step(d.lasth, d.r, h, g); if (!r2) continue;
            std::vector<int> ns;
            for (int x : cl) for (int j = 0; j <= MCAP; j++) { Cfg dd; Cfg cx = cfgs[x]; if (add_tok(cx, nu_of(h), g, j, 0, dd)) ns.push_back(get_id(dd)); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            if (ns.size() > maxsub) maxsub = ns.size();
            size_t before = subsets.size();
            int sub = get_subset(ns); if (subsets.size() > before) sumsub += ns.size();
            int t = get_state(sub, h, r2, (d.par + need_of(h)) & 1);
            if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
            trans[head * 6 + letter] = t;
        }
        if ((head & 0xFFFF) == 0xFFFF) { fprintf(stderr, "  states %zu / %zu, configurations %zu, subset entries %llu\n", head, ds.size(), cfgs.size(), sumsub); }
    }
    (void)cfg_eval;
    size_t nd = ds.size(); trans.resize(nd * 6, -1);
    printf("K=%d MCAP=%d JMAX=%d LMAX=%d KG=%d DEFER=%d: configurations %zu, deterministic states %zu, largest subset %zu, subset entries %llu\n", KWIN, MCAP, JMAX, LMAX, KG, DEFER, cfgs.size(), nd, maxsub, sumsub); fflush(stdout);
    // acceptance of state x for class c
    auto accC = [&](int c, int x) -> bool {
        if (ds[x].par != 0) return false;
        if (c == plain) return accplain[x] != 0;
        int t0 = cls_thr[c].first, t1 = cls_thr[c].second;
        if (tmax1[x] >= 0 && tmax1[x] >= t0) return true;
        if (tmax0[x] >= 0 && t1 < 99 && tmax0[x] >= t1) return true;
        return false;
    };
    if (dumpfile) {
        FILE *fd = fopen(dumpfile, "wb");
        int hdr[4] = {(int)nd, NC, plain, q0}; fwrite(hdr, sizeof(int), 4, fd);
        for (size_t x = 0; x < nd; x++) { int rec[9] = {ds[x].par, ds[x].lasth, ds[x].r, trans[x * 6], trans[x * 6 + 1], trans[x * 6 + 2], trans[x * 6 + 3], trans[x * 6 + 4], trans[x * 6 + 5]}; fwrite(rec, sizeof(int), 9, fd); }
        std::vector<unsigned char> col(nd);
        for (int c = 0; c < NC; c++) { for (size_t x = 0; x < nd; x++) col[x] = accC(c, (int)x) ? 1 : 0; fwrite(col.data(), 1, nd, fd); }
        int ng = (int)gad.size(); fwrite(&ng, sizeof(int), 1, fd);
        for (auto &kv : gad) {
            int k0 = (int)kv.first.size(); fwrite(&k0, sizeof(int), 1, fd);
            int pp[8] = {0, 0, 0, 0, 0, 0, 0, 0}; for (int i = 0; i < k0 && i < 8; i++) pp[i] = kv.first[i]; fwrite(pp, sizeof(int), 8, fd);
            int cnt = (int)kv.second.size(); fwrite(&cnt, sizeof(int), 1, fd);
            for (const Om &om : kv.second) { int rec[2] = {om.q, om.cls}; fwrite(rec, sizeof(int), 2, fd); }
        }
        fclose(fd);
        printf("dump written: %s\n", dumpfile); fflush(stdout);
    }
    auto starts_of = [&](const std::vector<int> &w, int upto, std::vector<std::pair<int, int> > &res) {
        res.clear();
        { int q = q0; for (int i = 0; i < upto && q >= 0; i++) q = trans[(size_t)q * 6 + w[i]]; if (q >= 0) res.push_back(std::make_pair(q, plain)); }
        for (int k0 = 1; k0 <= KG && k0 <= upto; k0++) {
            std::vector<int> p(w.begin(), w.begin() + k0); auto it = gad.find(p); if (it == gad.end()) continue;
            for (const Om &om : it->second) { int q = om.q; for (int i = k0; i < upto && q >= 0; i++) q = trans[(size_t)q * 6 + w[i]]; if (q >= 0) res.push_back(std::make_pair(q, om.cls)); }
        }
        std::sort(res.begin(), res.end()); res.erase(std::unique(res.begin(), res.end()), res.end());
    };
    if (SA > 0) {
        int A = SA; std::vector<int> w(A, 0); long long total = 0, fail = 0, printed = 0; std::vector<long long> hist(A + 1, 0);
        std::vector<int> rot(A); std::vector<std::pair<int, int> > st;
        std::vector<int> idx(A, -1); int k = 0;
        while (k >= 0) {
            idx[k]++;
            if (idx[k] > 5) { idx[k] = -1; k--; continue; }
            int c = idx[k];
            if (k > 0 && (!tightL(w[k - 1], c) || c < w[0])) continue;
            if (k >= 2 && block3(w[k - 2], w[k - 1], c)) continue;
            w[k] = c;
            if (k < A - 1) { k++; continue; }
            if (!tightL(w[A - 1], w[0])) continue;
            bool okr = true; for (int i = 0; i < A && okr; i++) if (block3(w[i], w[(i + 1) % A], w[(i + 2) % A])) okr = false;
            if (!okr) continue;
            int sg = 0, sh = 0; for (int i = 0; i < A; i++) { sg += w[i] % 3; sh += need_of(w[i] / 3 + 1); }
            if (sg % 3 != BMOD || (sh & 1)) continue;
            if (SB >= 0 && sg != SB) continue;
            bool canon = true;
            for (int r = 1; r < A && canon; r++) { int cmp = 0; for (int i = 0; i < A && !cmp; i++) { int x = w[(r + i) % A], y = w[i]; if (x != y) cmp = x < y ? -1 : 1; } if (cmp < 0) canon = false; }
            if (!canon) continue;
            total++;
            int good = 0;
            for (int r = 0; r < A; r++) {
                for (int i = 0; i < A; i++) rot[i] = w[(r + i) % A];
                starts_of(rot, A, st);
                bool okk = false; for (auto &pr : st) if (accC(pr.second, pr.first)) { okk = true; break; }
                if (okk) good++;
            }
            hist[good]++;
            if (!good) { fail++; if (printed < maxprint) { printed++; printf("  no origin:"); for (int i = 0; i < A; i++) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3); printf("   (b=%d)\n", sg); } }
        }
        printf("a=%d b=%d: rings %lld, without an accepted origin %lld\n", A, SB, total, fail);
        printf("  accepted origins -> rings:"); for (int kk = 0; kk <= A; kk++) if (hist[kk]) printf(" %d:%lld", kk, hist[kk]); printf("\n"); fflush(stdout);
    }
    if (LUmax >= 3 && LSmax >= 1) {
        std::vector<int> rhead(nd + 1, 0), redge;
        { for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) rhead[y + 1]++; }
          for (size_t x = 0; x < nd; x++) rhead[x + 1] += rhead[x];
          redge.resize(rhead[nd]); std::vector<int> fillp(rhead.begin(), rhead.end() - 1);
          for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) redge[fillp[y]++] = (int)x; } }
        struct U { std::vector<int> w; std::vector<std::pair<int, int> > st; };
        std::vector<U> us;
        for (int LU = 3; LU <= LUmax; LU++) {
            std::vector<int> ui(LU, 0);
            while (true) {
                bool ok = true; for (int i = 0; i + 1 < LU && ok; i++) if (!tightL(ui[i], ui[i + 1])) ok = false;
                for (int i = 0; i + 2 < LU && ok; i++) if (block3(ui[i], ui[i + 1], ui[i + 2])) ok = false;
                if (ok) { U u; u.w = ui; starts_of(ui, LU, u.st); if (!u.st.empty()) us.push_back(u); }
                int i = LU - 1; while (i >= 0 && ui[i] == 5) { ui[i] = 0; i--; }
                if (i < 0) break;
                ui[i]++;
            }
        }
        FILE *fo = fopen(outfile, "w");
        struct Fac { unsigned long long code; unsigned char len, ls; };
        std::vector<Fac> facs;
        std::map<std::pair<int, int>, std::pair<long long, long long> > stat;
        std::vector<char> cogood(nd); std::vector<int> stq;
        std::vector<std::vector<char> > cobadC(NC, std::vector<char>(nd));
        std::vector<std::vector<char> > accCol(NC, std::vector<char>(nd));
        for (int c = 0; c < NC; c++) for (size_t x = 0; x < nd; x++) accCol[c][x] = accC(c, (int)x) ? 1 : 0;
        // classes actually used by some start
        std::vector<char> used(NC, 0); for (const U &u : us) for (auto &pr : u.st) used[pr.second] = 1;
        for (int LS = 1; LS <= LSmax; LS++) {
            std::vector<int> si(LS, 0);
            while (true) {
                bool oks = true; for (int i = 0; i + 1 < LS && oks; i++) if (!tightL(si[i], si[i + 1])) oks = false;
                for (int i = 0; i + 2 < LS && oks; i++) if (block3(si[i], si[i + 1], si[i + 2])) oks = false;
                if (oks) {
                    std::vector<int> img(nd);
                    for (size_t x = 0; x < nd; x++) { int y = (int)x; for (int i = 0; i < LS && y >= 0; i++) y = trans[(size_t)y * 6 + si[i]]; img[x] = (y >= 0 && ds[y].par == 0) ? y : -1; }
                    std::fill(cogood.begin(), cogood.end(), 0); stq.clear();
                    for (size_t x = 0; x < nd; x++) if (img[x] >= 0) { cogood[x] = 1; stq.push_back((int)x); }
                    while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!cogood[y]) { cogood[y] = 1; stq.push_back(y); } } }
                    for (int c = 0; c < NC; c++) if (used[c]) {
                        std::vector<char> &cb = cobadC[c]; std::fill(cb.begin(), cb.end(), 0); stq.clear();
                        for (size_t x = 0; x < nd; x++) if (img[x] >= 0 && !accCol[c][img[x]]) { cb[x] = 1; stq.push_back((int)x); }
                        while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!cb[y]) { cb[y] = 1; stq.push_back(y); } } }
                    }
                    for (const U &u : us) {
                        int LU = (int)u.w.size();
                        std::vector<int> f(si); f.insert(f.end(), u.w.begin(), u.w.end());
                        bool okf = true; for (size_t i = 0; i + 1 < f.size() && okf; i++) if (!tightL(f[i], f[i + 1])) okf = false;
                        for (size_t i = 0; i + 2 < f.size() && okf; i++) if (block3(f[i], f[i + 1], f[i + 2])) okf = false;
                        if (!okf) continue;
                        bool any = false, univ = false;
                        for (auto &pr : u.st) { if (cogood[pr.first]) { any = true; if (!cobadC[pr.second][pr.first]) { univ = true; break; } } }
                        if (!any) continue;
                        auto &s2 = stat[std::make_pair(LS, LU)]; s2.second++;
                        if (univ) { s2.first++; unsigned long long cd = 0; for (int l : f) cd = cd * 6 + l; Fac fc; fc.code = cd; fc.len = (unsigned char)f.size(); fc.ls = (unsigned char)LS; facs.push_back(fc); }
                    }
                }
                int i = LS - 1; while (i >= 0 && si[i] == 5) { si[i] = 0; i--; }
                if (i < 0) break;
                si[i]++;
            }
        }
        std::sort(facs.begin(), facs.end(), [](const Fac &a, const Fac &b) { if (a.len != b.len) return a.len < b.len; return a.code < b.code; });
        { int maxl = 0; for (auto &fc : facs) if (fc.len > maxl) maxl = fc.len;
          std::vector<std::unordered_set<unsigned long long> > mins(maxl + 1); long long kept = 0; std::vector<unsigned long long> p6(maxl + 2, 1); for (int i = 1; i <= maxl + 1; i++) p6[i] = p6[i - 1] * 6;
          unsigned long long lastcode = ~0ULL; int lastlen = -1;
          for (auto &fc : facs) {
              if (fc.code == lastcode && fc.len == lastlen) continue;
              lastcode = fc.code; lastlen = fc.len;
              bool has = false;
              for (int l = 1; l < fc.len && !has; l++) { if (mins[l].empty()) continue; for (int st = 0; st + l <= fc.len && !has; st++) { unsigned long long sub = (fc.code / p6[fc.len - st - l]) % p6[l]; if (mins[l].count(sub)) has = true; } }
              if (has) continue;
              mins[fc.len].insert(fc.code); kept++;
              if (fo) { std::string w; unsigned long long cd = fc.code; for (int i = 0; i < fc.len; i++) { w.push_back((char)(48 + cd % 6)); cd /= 6; } std::reverse(w.begin(), w.end()); fprintf(fo, "%s %d\n", w.c_str(), (int)fc.ls); }
          }
          printf("universal seams found %zu, written (containing no shorter one) %lld\n", facs.size(), kept); }
        if (fo) fclose(fo);
        for (auto &kv : stat) printf("seams (last %d | first %d): %lld universal of %lld\n", kv.first.first, kv.first.second, kv.second.first, kv.second.second);
    }
    return 0;
}
