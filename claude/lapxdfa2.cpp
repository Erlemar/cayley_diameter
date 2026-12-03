// One lap with a leftover, as an exact automaton over the tight alphabet: universal seams and ring scans.
//
// Letters: index (h-1)*3+g, h in {1,2}, g in {0,1,2}; consecutive letters tight (g <= h_prev <= g + h) and
// block-free.  A ring is read going left from an origin (the order of the lap).
//
// Model (TILING_MODEL.md, sections 19-21): list of tokens (left-mover | right-mover with need 0..2, age, jumps
// made), m <= MCAP stored triples, a flag "a packet was left behind".
//   ADD     the next right-mover enters on the left with its gap plus 3j stored left-movers; it hops over the
//           other m - j triples (window of at most K right-movers)
//   JUMP    perfect (no older right-mover among the next three tokens) or type (a) (exactly one older, both
//           needy, both needs - 1)
//   STORE   three left-movers together go to the store; right-movers on their left hop once
//   DROP    the rightmost right-mover leaves the list, with the left-movers behind it, when its need is 0
// No right-mover makes more than JMAX jumps.  Accept: all needs 0 and a packet (stored, in the list, left behind).
//
// Leftover: the first k0 <= 3 right-movers of the lap (the gadget) may be dropped with a need.  They are all
// dropped before the fourth right-mover enters; the string X they form at the wall is cut at its leftmost needy
// right-mover, and after the last letter of the ring its right-movers enter the window again, as the youngest
// ones (they stand in front of the list in the ring).  X must be in natural order from its cut on.
//
// usage: lapxdfa2 K MCAP JMAX LUmax LSmax outfile [LMAX=16] [GAD=1] [scan_a=0] [scan_b=-1] [maxprint=0] [dumpfile] [DEFER=1]
//   DEFER 1: two consecutive right-movers that entered with need 1 and were never in a jump of type (a) may leave
//   the list together (a deferred pair of Lemma 18).  Only seams that contain no shorter seam are written.
//   writes the universal seams (sigma | u), |u| = 3..LUmax, |sigma| = 1..LSmax, as lines "<digits of sigma u> <LS>"
//   GAD = 0: no leftover (plain lap).   scan_a > 0: test all rings with scan_a right-movers (scan_b left-movers,
//   -1 = any multiple of 3) and report those with no accepted origin.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <unordered_map>
#include <algorithm>
static int KWIN = 3, MCAP = 2, JMAX = 3, LMAX = 16;
typedef std::string Cfg;                 // tokens ..., last byte = m | pk << 3
// right-mover token: 1 + nu + 4 * age + 12 * jumps; nu = 0, 1, 2: need; nu = 3: need 1 and never in a jump of type (a)
static inline int tnu(unsigned char t) { return (t - 1) % 4; }
static inline int tneed(unsigned char t) { int v = (t - 1) % 4; return v == 3 ? 1 : v; }
static inline int tage(unsigned char t) { return ((t - 1) / 4) % 3; }
static inline int tjc(unsigned char t) { return (t - 1) / 12; }
static inline unsigned char mk(int nu, int age, int jc) { return (unsigned char)(1 + nu + 4 * age + 12 * jc); }
static int DEFER = 1;
static inline int mof(unsigned char b) { return b & 7; }
static inline int pkof(unsigned char b) { return (b >> 3) & 1; }
// ---- raw moves on a token list (no trailing byte); ages are compared as they stand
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
// ---- configurations of the main automaton (ages renumbered 0..k-1)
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
    // deferred pair: the two rightmost right-movers, both marked, in natural order
    if (DEFER && prev >= 0 && tnu((unsigned char)c[last]) == 3 && tnu((unsigned char)c[prev]) == 3 && tage((unsigned char)c[prev]) > tage((unsigned char)c[last])) {
        int tail = len - 1 - last, between = last - prev - 1; int pk1 = pk0 | ((tail >= 3 || between >= 3) ? 1 : 0);
        Cfg d = c.substr(0, prev); d.push_back((char)(m | (pk1 << 3))); if (normalize(d)) out.push_back(d);
    }
}
// a right-mover with need nu, gap g and jc0 jumps already made enters; j stored triples go into its gap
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
    if (g == 0 && h == lasth) { if (r >= 2) return 0; return r + 1; }
    return 1;
}
// ---- virtual letters and the sets "can finish after these virtual letters"
// virtual letter code: need + 3 * gap + 48 * jc (gap <= 15)
static std::map<std::vector<int>, int> sfx_id; static std::vector<std::vector<int> > sfx_seq;
static std::vector<std::vector<char> > finmemo;     // per suffix: 0 unknown, 1 yes, 2 no
static int get_sfx(const std::vector<int> &s) {
    auto it = sfx_id.find(s); if (it != sfx_id.end()) return it->second;
    int id = (int)sfx_seq.size(); sfx_id[s] = id; sfx_seq.push_back(s); finmemo.emplace_back();
    return id;
}
static bool fin(int c, int sfx) {
    if (finmemo[sfx].size() < cfgs.size()) finmemo[sfx].resize(cfgs.size() + 1024, 0);
    if (finmemo[sfx][c]) return finmemo[sfx][c] == 1;
    bool res = false;
    const std::vector<int> seq = sfx_seq[sfx];
    if (seq.empty()) { Cfg cx = cfgs[c]; res = accepting(cx); }
    else {
        int v = seq[0]; int nu = v % 3, g = (v / 3) % 16, jc0 = v / 48;
        std::vector<int> rest(seq.begin() + 1, seq.end()); int rs = get_sfx(rest);
        for (int j = 0; j <= MCAP && !res; j++) { Cfg d; Cfg cx = cfgs[c]; if (add_tok(cx, nu, g, j, jc0, d)) { int y = get_id(d); if (fin(y, rs)) res = true; } }
    }
    if (!res) { ensure(c); std::vector<int> js = jsucc[c]; for (int y : js) { if (fin(y, sfx)) { res = true; break; } } }
    if (finmemo[sfx].size() < cfgs.size()) finmemo[sfx].resize(cfgs.size() + 1024, 0);
    finmemo[sfx][c] = res ? 1 : 2;
    return res;
}
// ---- the gadget: all outcomes for a word p of k0 letters
struct Outc { std::vector<int> vl; int rho, m; bool operator<(const Outc &o) const { if (vl != o.vl) return vl < o.vl; if (rho != o.rho) return rho < o.rho; return m < o.m; } };
static void gadget(const std::vector<int> &p, std::set<Outc> &outs) {
    int k0 = (int)p.size();
    struct S { int nread; std::string c; int m; std::string X; };
    std::vector<S> stack; std::set<std::string> seen;
    S s0; s0.nread = 0; s0.m = 0; stack.push_back(s0);
    while (!stack.empty()) {
        S s = stack.back(); stack.pop_back();
        std::string key; key.push_back((char)s.nread); key.push_back((char)s.m); key += s.c; key.push_back((char)255); key += s.X;
        if (!seen.insert(key).second) continue;
        int len = (int)s.c.size(); int last = -1, nact = 0;
        for (int i = 0; i < len; i++) if (s.c[i]) { last = i; nact++; }
        if (s.nread == k0 && nact == 0) {
            // outcome: cut X at its leftmost needy right-mover
            int first = -1; for (int i = 0; i < (int)s.X.size(); i++) { unsigned char t = (unsigned char)s.X[i]; if (t && tneed(t)) { first = i; break; } }
            if (first >= 0 && len <= 5) {
                std::vector<int> vl; bool ok = true; int prevage = -1; int tail = 0;
                for (int i = (int)s.X.size() - 1; i >= first && ok; i--) {
                    unsigned char t = (unsigned char)s.X[i];
                    if (!t) { tail++; continue; }
                    if (tage(t) <= prevage) ok = false;       // from right to left the ages must increase (natural order)
                    prevage = tage(t);
                    if (tail > 15) ok = false;
                    vl.push_back(tneed(t) + 3 * tail + 48 * tjc(t)); tail = 0;
                }
                if (ok) { Outc o; o.vl = vl; o.rho = len; o.m = s.m; outs.insert(o); }
            }
            continue;
        }
        // jumps and stores
        { std::vector<std::pair<std::string, int> > raw; jump_store_raw(s.c, s.m, raw); for (auto &pr : raw) { S t = s; t.c = pr.first; t.m = pr.second; stack.push_back(t); } }
        // drop the rightmost right-mover (any need), recorded
        if (last >= 0) { S t = s; t.X = s.c.substr(last) + s.X; t.c = s.c.substr(0, last); if (t.X.size() <= 20) stack.push_back(t); }
        // add the next gadget right-mover
        if (s.nread < k0 && nact < KWIN) {
            int letter = p[s.nread]; int h = letter / 3 + 1, g = letter % 3;
            for (int j = 0; j <= s.m; j++) {
                if (s.m - j > JMAX) continue;
                S t = s; std::string d; d.push_back((char)mk(h == 1 ? 3 : 2, s.nread, s.m - j));
                for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
                d += s.c; if ((int)d.size() > LMAX) continue;
                t.c = d; t.m = s.m - j; t.nread++; stack.push_back(t);
            }
        }
    }
}
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static inline bool block3(int a, int b, int c) { return b % 3 == 0 && c % 3 == 0 && a / 3 == b / 3 && b / 3 == c / 3; }
int main(int argc, char **argv) {
    KWIN = atoi(argv[1]); MCAP = atoi(argv[2]); JMAX = atoi(argv[3]);
    int LUmax = atoi(argv[4]), LSmax = atoi(argv[5]); const char *outfile = argv[6];
    if (argc > 7) LMAX = atoi(argv[7]);
    int GAD = argc > 8 ? atoi(argv[8]) : 1;
    int SA = argc > 9 ? atoi(argv[9]) : 0, SB = argc > 10 ? atoi(argv[10]) : -1; long long maxprint = argc > 11 ? atoll(argv[11]) : 0;
    const char *dumpfile = argc > 12 ? argv[12] : nullptr;
    if (argc > 13) DEFER = atoi(argv[13]);
    // ---- deterministic automaton with several start states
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
    auto start_state = [&](int rho, int m, int lasth, int r, int par) {
        Cfg c(rho, (char)0); c.push_back((char)m); std::vector<int> v; v.push_back(get_id(c)); int sub = get_subset(v);
        return get_state(sub, lasth, r, par);
    };
    int q0 = start_state(0, 0, 0, 0, 0);
    // ---- gadget outcomes for every word of 1..3 letters
    struct Om { int tag; int q; };          // tag = suffix id of the virtual letters, q = start state
    std::map<std::vector<int>, std::vector<Om> > gad;     // prefix p -> outcomes
    std::set<int> tagset; tagset.insert(get_sfx(std::vector<int>()));
    if (GAD) {
        long long nout = 0;
        for (int k0 = 1; k0 <= 3; k0++) {
            std::vector<int> p(k0, 0);
            while (true) {
                bool ok = true; int lasth = 0, r = 0, par = 0;
                for (int i = 0; i < k0 && ok; i++) { int h = p[i] / 3 + 1, g = p[i] % 3; int r2 = step(lasth, r, h, g); if (!r2) ok = false; lasth = h; r = r2; par ^= (h & 1); }
                if (ok) {
                    std::set<Outc> outs; gadget(p, outs);
                    std::vector<Om> v;
                    for (const Outc &o : outs) { Om om; om.tag = get_sfx(o.vl); om.q = start_state(o.rho, o.m, lasth, r, par); v.push_back(om); tagset.insert(om.tag); nout++; }
                    gad[p] = v;
                }
                int i = k0 - 1; while (i >= 0 && p[i] == 5) { p[i] = 0; i--; }
                if (i < 0) break;
                p[i]++;
            }
        }
        printf("gadget: %zu prefixes, %lld outcomes, %zu distinct leftovers, %zu start states\n", gad.size(), nout, tagset.size() - 1, ds.size()); fflush(stdout);
    }
    std::vector<int> mark; int stamp = 0; size_t maxsub = 0; unsigned long long sumsub = 0;
    for (size_t head = 0; head < ds.size(); head++) {
        D d = ds[head];
        if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
        std::vector<int> cl; stamp++;
        { std::vector<int> st = subsets[d.sub];
          if (mark.size() < cfgs.size() + 16) mark.resize(cfgs.size() * 2 + 1024, -1);
          for (int x : st) mark[x] = stamp;
          while (!st.empty()) { int x = st.back(); st.pop_back(); cl.push_back(x); ensure(x); if (mark.size() < cfgs.size() + 16) mark.resize(cfgs.size() * 2 + 1024, -1);
              std::vector<int> js = jsucc[x]; for (int y : js) if (mark[y] != stamp) { mark[y] = stamp; st.push_back(y); } } }
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3;
            int r2 = step(d.lasth, d.r, h, g); if (!r2) continue;
            std::vector<int> ns;
            for (int x : cl) for (int j = 0; j <= MCAP; j++) { Cfg dd; Cfg cx = cfgs[x]; if (add_tok(cx, h == 1 ? 3 : 2, g, j, 0, dd)) ns.push_back(get_id(dd)); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            if (ns.size() > maxsub) maxsub = ns.size();
            size_t before = subsets.size();
            int sub = get_subset(ns); if (subsets.size() > before) sumsub += ns.size();
            int t = get_state(sub, h, r2, (d.par + h) & 1);
            if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
            trans[head * 6 + letter] = t;
        }
        if ((head & 0xFFFF) == 0xFFFF) { fprintf(stderr, "  states %zu / %zu, configurations %zu, subset entries %llu\n", head, ds.size(), cfgs.size(), sumsub); }
    }
    size_t nd = ds.size(); trans.resize(nd * 6, -1);
    printf("K=%d MCAP=%d JMAX=%d LMAX=%d: configurations %zu, deterministic states %zu, largest subset %zu, subset entries %llu\n", KWIN, MCAP, JMAX, LMAX, cfgs.size(), nd, maxsub, sumsub); fflush(stdout);
    // ---- acceptance per leftover
    std::vector<int> tags(tagset.begin(), tagset.end()); int NT = (int)tags.size();
    std::vector<std::vector<char> > accT(NT, std::vector<char>(nd, 0));
    for (int ti = 0; ti < NT; ti++) for (size_t x = 0; x < nd; x++) if (ds[x].par == 0) {
        std::vector<int> sub = subsets[ds[x].sub];
        for (int c : sub) if (fin(c, tags[ti])) { accT[ti][x] = 1; break; }
    }
    // classes of leftovers with equal acceptance
    std::vector<int> cls(NT, -1); std::vector<int> rep; std::map<int, int> tag2cls;
    for (int ti = 0; ti < NT; ti++) { for (size_t k = 0; k < rep.size(); k++) if (accT[rep[k]] == accT[ti]) { cls[ti] = (int)k; break; } if (cls[ti] < 0) { cls[ti] = (int)rep.size(); rep.push_back(ti); } tag2cls[tags[ti]] = cls[ti]; }
    int NC = (int)rep.size(); int plain = tag2cls[get_sfx(std::vector<int>())];
    printf("leftovers %d (with the empty one), classes of equal acceptance %d, configurations now %zu\n", NT, NC, cfgs.size()); fflush(stdout);
    auto accC = [&](int c, int x) { return accT[rep[c]][x]; };
    // ---- dump for other tools (binary): nd, NC, plain class, q0; per state par, lasth, r, six transitions;
    // acceptance of every class; the gadget table
    if (dumpfile) {
        FILE *fd = fopen(dumpfile, "wb");
        int hdr[4] = {(int)nd, NC, plain, q0}; fwrite(hdr, sizeof(int), 4, fd);
        for (size_t x = 0; x < nd; x++) { int rec[9] = {ds[x].par, ds[x].lasth, ds[x].r, trans[x * 6], trans[x * 6 + 1], trans[x * 6 + 2], trans[x * 6 + 3], trans[x * 6 + 4], trans[x * 6 + 5]}; fwrite(rec, sizeof(int), 9, fd); }
        for (int c = 0; c < NC; c++) fwrite(accT[rep[c]].data(), 1, nd, fd);
        int ng = (int)gad.size(); fwrite(&ng, sizeof(int), 1, fd);
        for (auto &kv : gad) {
            int k0 = (int)kv.first.size(); fwrite(&k0, sizeof(int), 1, fd);
            int pp[3] = {0, 0, 0}; for (int i = 0; i < k0; i++) pp[i] = kv.first[i]; fwrite(pp, sizeof(int), 3, fd);
            int cnt = (int)kv.second.size(); fwrite(&cnt, sizeof(int), 1, fd);
            for (const Om &om : kv.second) { int rec[2] = {om.q, tag2cls[om.tag]}; fwrite(rec, sizeof(int), 2, fd); }
        }
        fclose(fd);
        printf("dump written: %s\n", dumpfile); fflush(stdout);
    }
    // ---- all starts for a word: plain, and the gadget outcomes of its prefixes of 1..3 letters
    auto starts_of = [&](const std::vector<int> &w, int upto, std::vector<std::pair<int, int> > &res) {
        // returns pairs (state after reading w[0..upto), class)
        res.clear();
        { int q = q0; for (int i = 0; i < upto && q >= 0; i++) q = trans[(size_t)q * 6 + w[i]]; if (q >= 0) res.push_back(std::make_pair(q, plain)); }
        if (!GAD) return;
        for (int k0 = 1; k0 <= 3 && k0 <= upto; k0++) {
            std::vector<int> p(w.begin(), w.begin() + k0); auto it = gad.find(p); if (it == gad.end()) continue;
            for (const Om &om : it->second) { int q = om.q; for (int i = k0; i < upto && q >= 0; i++) q = trans[(size_t)q * 6 + w[i]]; if (q >= 0) res.push_back(std::make_pair(q, tag2cls[om.tag])); }
        }
        std::sort(res.begin(), res.end()); res.erase(std::unique(res.begin(), res.end()), res.end());
    };
    // ---- ring scan
    if (SA > 0) {
        int A = SA; std::vector<int> w(A, 0); long long total = 0, fail = 0, printed = 0; std::vector<long long> hist(A + 1, 0);
        std::vector<int> rot(A); std::vector<std::pair<int, int> > st;
        // iterative enumeration of necklaces by depth-first search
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
            int sg = 0, sh = 0; for (int i = 0; i < A; i++) { sg += w[i] % 3; sh += w[i] / 3 + 1; }
            if (sg % 3 || (sh & 1)) continue;
            if (SB >= 0 && sg != SB) continue;
            bool canon = true;
            for (int r = 1; r < A && canon; r++) { int cmp = 0; for (int i = 0; i < A && !cmp; i++) { int x = w[(r + i) % A], y = w[i]; if (x != y) cmp = x < y ? -1 : 1; } if (cmp < 0) canon = false; }
            if (!canon) continue;
            total++;
            int good = 0;
            for (int r = 0; r < A; r++) {
                for (int i = 0; i < A; i++) rot[i] = w[(r + i) % A];
                starts_of(rot, A, st);
                bool okk = false; for (auto &pr : st) if (ds[pr.first].par == 0 && accC(pr.second, pr.first)) { okk = true; break; }
                if (okk) good++;
            }
            hist[good]++;
            if (!good) { fail++; if (printed < maxprint) { printed++; printf("  no origin:"); for (int i = 0; i < A; i++) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3); printf("   (b=%d)\n", sg); } }
        }
        printf("a=%d b=%d: rings %lld, without an accepted origin %lld\n", A, SB, total, fail);
        printf("  accepted origins -> rings:"); for (int kk = 0; kk <= A; kk++) if (hist[kk]) printf(" %d:%lld", kk, hist[kk]); printf("\n"); fflush(stdout);
    }
    // ---- universal seams
    if (LUmax >= 3 && LSmax >= 1) {
        // reverse edges
        std::vector<int> rhead(nd + 1, 0), redge;
        { for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) rhead[y + 1]++; }
          for (size_t x = 0; x < nd; x++) rhead[x + 1] += rhead[x];
          redge.resize(rhead[nd]); std::vector<int> fillp(rhead.begin(), rhead.end() - 1);
          for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) redge[fillp[y]++] = (int)x; } }
        // all words u with their starts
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
        std::map<std::pair<int, int>, std::pair<long long, long long> > stat;     // (LS, LU) -> (universal, candidates)
        std::vector<char> cogood(nd), cobad(nd); std::vector<int> stq;
        std::vector<std::vector<char> > cobadC(NC, std::vector<char>(nd));
        for (int LS = 1; LS <= LSmax; LS++) {
            std::vector<int> si(LS, 0);
            while (true) {
                bool oks = true; for (int i = 0; i + 1 < LS && oks; i++) if (!tightL(si[i], si[i + 1])) oks = false;
                for (int i = 0; i + 2 < LS && oks; i++) if (block3(si[i], si[i + 1], si[i + 2])) oks = false;
                if (oks) {
                    // image of every state under sigma
                    std::vector<int> img(nd);
                    for (size_t x = 0; x < nd; x++) { int y = (int)x; for (int i = 0; i < LS && y >= 0; i++) y = trans[(size_t)y * 6 + si[i]]; img[x] = (y >= 0 && ds[y].par == 0) ? y : -1; }
                    // states from which a readable even word ending in sigma exists
                    std::fill(cogood.begin(), cogood.end(), 0); stq.clear();
                    for (size_t x = 0; x < nd; x++) if (img[x] >= 0) { cogood[x] = 1; stq.push_back((int)x); }
                    while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!cogood[y]) { cogood[y] = 1; stq.push_back(y); } } }
                    for (int c = 0; c < NC; c++) {
                        std::vector<char> &cb = cobadC[c]; std::fill(cb.begin(), cb.end(), 0); stq.clear();
                        for (size_t x = 0; x < nd; x++) if (img[x] >= 0 && !accC(c, img[x])) { cb[x] = 1; stq.push_back((int)x); }
                        while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!cb[y]) { cb[y] = 1; stq.push_back(y); } } }
                    }
                    for (const U &u : us) {
                        int LU = (int)u.w.size();
                        // junction sigma -> u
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
        // keep the factors that contain no shorter universal seam
        std::sort(facs.begin(), facs.end(), [](const Fac &a, const Fac &b) { if (a.len != b.len) return a.len < b.len; return a.code < b.code; });
        { int maxl = 0; for (auto &fc : facs) if (fc.len > maxl) maxl = fc.len;
          std::vector<std::set<unsigned long long> > mins(maxl + 1); long long kept = 0; std::vector<unsigned long long> p6(maxl + 2, 1); for (int i = 1; i <= maxl + 1; i++) p6[i] = p6[i - 1] * 6;
          unsigned long long lastcode = ~0ULL; int lastlen = -1;
          for (auto &fc : facs) {
              if (fc.code == lastcode && fc.len == lastlen) continue;      // the same factor with another cut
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
