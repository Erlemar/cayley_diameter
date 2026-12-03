// One genuine lap in the moving frame for a FAMILY of ring words (a subset of the tight letters), with a bound
// on the number of jumps of every right-mover.  Exact subset construction, universal seams, and the list of the
// seams as words, for the cover computation (seam_cover.py).
//
// Letters: index (h-1)*3+g, h in {1,2} (skipped left-movers = need), g in {0,1,2} (left-movers between the
// right-mover and the previous one, which stands on its right).  The family is the set of words over the letters
// listed in LETTERS in which consecutive letters are tight (g <= h_prev <= g + h) and block-free.
//
// Model (see TILING_MODEL.md, section 19): configuration = list of tokens from the newest right-mover to the last
// finished one, and the number m <= MCAP of stored triples.
//   token: left-mover | right-mover (need 0..2, age in the window, jumps made 0..JMAX)
//   JUMP    a right-mover jumps over the next three tokens: perfect (left-movers, newer right-movers) or type (a)
//           (exactly one older right-mover, both needy; both needs - 1)
//   STORE   three left-movers that stand together go to the store; every right-mover on their left hops once
//           (never done automatically; the list may hold at most LMAX tokens)
//   RETIRE  the rightmost right-mover if it is the oldest and has need 0; or the two rightmost X, Y if X is the
//           oldest, Y the second oldest, both need 0
//   ADD     if fewer than K right-movers are in the window: the next right-mover enters; j of the m stored triples
//           are put into its gap and it hops over the other m - j
// No right-mover makes more than JMAX jumps (hops included).
// Accept: all letters read, all needs 0, and (m >= 1 or three left-movers together in the list).
//
// usage: lapfam2 K MCAP JMAX letters LUmax LSmax [outfile] [LMAX=16] [INITM=0] [RMODE=0] [dfafile]
//   RMODE 1: the rightmost right-mover of the list retires as soon as its need is 0, whatever its age (the
//   returns it is owed are perfect jumps and are made by the final sweep)
//   letters: string of letter indices, e.g. "14" for the family "every gap is 1"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
static int KWIN, MCAP, JMAX, RMODE = 0;     // RMODE 1: the rightmost right-mover retires when its need is 0, whatever its age
static inline int mof(unsigned char b) { return b & 7; }
static inline int pkof(unsigned char b) { return (b >> 3) & 1; }
typedef std::string Cfg;                 // tokens ..., last byte = m
// right-mover token: 1 + nu + 3 * age + 9 * jumps
static inline int tnu(unsigned char t) { return (t - 1) % 3; }
static inline int tage(unsigned char t) { return ((t - 1) / 3) % 3; }
static inline int tjc(unsigned char t) { return (t - 1) / 9; }
static inline unsigned char mk(int nu, int age, int jc) { return (unsigned char)(1 + nu + 3 * age + 9 * jc); }
// no left-mover is ever stored automatically; a list longer than LMAX tokens is not allowed
static int LMAX = 16;
static bool normalize(Cfg &c) {
    int len = (int)c.size() - 1;
    if (len > LMAX) return false;
    // renumber ages 0..k-1
    std::vector<int> ages; for (int i = 0; i < len; i++) if (c[i]) ages.push_back(tage((unsigned char)c[i]));
    std::sort(ages.begin(), ages.end());
    for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)c[i]; if (t) { int r = (int)(std::find(ages.begin(), ages.end(), tage(t)) - ages.begin()); c[i] = (char)mk(tnu(t), r, tjc(t)); } }
    return true;
}
static bool accepting(const Cfg &c) {
    int len = (int)c.size() - 1; int m = mof((unsigned char)c[len]);
    int run = 0; bool pk = m >= 1 || pkof((unsigned char)c[len]);
    for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)c[i]; if (!t) { run++; if (run >= 3) pk = true; } else { if (tnu(t)) return false; run = 0; } }
    return pk;
}
static void moves(const Cfg &c, std::vector<Cfg> &out) {
    int len = (int)c.size() - 1; int m = mof((unsigned char)c[len]); int pk0 = pkof((unsigned char)c[len]);
    std::vector<int> pos; for (int i = 0; i < len; i++) if (c[i]) pos.push_back(i);
    int nact = (int)pos.size();
    for (int p = 0; p + 3 < len; p++) {
        unsigned char x = (unsigned char)c[p]; if (!x) continue;
        if (tjc(x) >= JMAX) continue;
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
        if (normalize(d)) out.push_back(d);
    }
    // STORE (only when the store is not full)
    if (m < MCAP) {
        int i = 0;
        while (i < len) {
            if (c[i]) { i++; continue; }
            int j = i; while (j < len && c[j] == 0) j++;
            if (j - i >= 3) {
                Cfg d = c; bool ok = true;
                for (int q = 0; q < i && ok; q++) { unsigned char t = (unsigned char)d[q]; if (t) { if (tjc(t) >= JMAX) ok = false; else d[q] = (char)mk(tnu(t), tage(t), tjc(t) + 1); } }
                if (ok) { d.erase(i, 3); d[d.size() - 1] = (char)((m + 1) | (pk0 << 3)); if (normalize(d)) out.push_back(d); }
            }
            i = j;
        }
    }
    if (nact > 0) {
        int last = pos[nact - 1];
        // a packet left behind (three or more left-movers after the retiring right-mover) stays for ever
        int tail = len - 1 - last; int pk1 = pk0 | (tail >= 3 ? 1 : 0);
        if (RMODE == 1) {
            if (tnu((unsigned char)c[last]) == 0) { Cfg d = c.substr(0, last); d.push_back((char)(m | (pk1 << 3))); if (normalize(d)) out.push_back(d); }
        } else {
            if (tage((unsigned char)c[last]) == 0 && tnu((unsigned char)c[last]) == 0) { Cfg d = c.substr(0, last); d.push_back((char)(m | (pk1 << 3))); if (normalize(d)) out.push_back(d); }
            if (nact >= 2) {
                int x = pos[nact - 2];
                if (tage((unsigned char)c[x]) == 0 && tage((unsigned char)c[last]) == 1 && tnu((unsigned char)c[x]) == 0 && tnu((unsigned char)c[last]) == 0) { Cfg d = c.substr(0, x); d.push_back((char)(m | (pk1 << 3))); if (normalize(d)) out.push_back(d); }
            }
        }
    }
}
static bool add_car(const Cfg &c, int h, int g, int j, Cfg &d) {
    int len = (int)c.size() - 1; int m = mof((unsigned char)c[len]); int pk0 = pkof((unsigned char)c[len]);
    int nact = 0; for (int i = 0; i < len; i++) if (c[i]) nact++;
    if (nact >= KWIN || j > m) return false;
    if (m - j > JMAX) return false;
    d.clear(); d.push_back((char)mk(h, nact, m - j));      // it hops over the m - j triples that stay in the store
    for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
    d.append(c, 0, len); d.push_back((char)((m - j) | (pk0 << 3)));
    return normalize(d);
}
static std::unordered_map<std::string, int> cfg_id; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > jsucc;
static int get_id(const Cfg &c) {
    auto it = cfg_id.find(c); if (it != cfg_id.end()) return it->second;
    int id = (int)cfgs.size(); cfg_id[c] = id; cfgs.push_back(c); jsucc.emplace_back();
    return id;
}
static inline int step(int lasth, int r, int h, int g) {
    if (lasth == 0) return 1;
    if (!(g <= lasth && lasth <= g + h)) return 0;
    if (g == 0 && h == lasth) { if (r >= 2) return 0; return r + 1; }
    return 1;
}
int main(int argc, char **argv) {
    KWIN = atoi(argv[1]); MCAP = atoi(argv[2]); JMAX = atoi(argv[3]);
    std::vector<int> LET; for (const char *p = argv[4]; *p; p++) LET.push_back(*p - 48);
    int LUmax = atoi(argv[5]), LSmax = atoi(argv[6]);
    const char *outfile = argc > 7 ? argv[7] : nullptr;
    if (argc > 8) LMAX = atoi(argv[8]);
    int INITM = argc > 9 ? atoi(argv[9]) : 0;
    if (argc > 10) RMODE = atoi(argv[10]);
    const char *dfafile = argc > 11 ? argv[11] : "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/lapfam_dfa.txt";      // stored triples at the start (a ring with free triples at the origin)
    Cfg start; start.push_back((char)INITM);
    int sid = get_id(start);
    std::vector<char> jdone;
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
    // deterministic automaton: state = (set of configurations right after a letter, last h, run, parity)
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
    { std::vector<int> v0; v0.push_back(sid); int s0 = get_subset(v0); ds.push_back({s0, 0, 0, 0}); dmap[dkey(s0, 0, 0, 0)] = 0; }
    std::vector<int> mark; int stamp = 0; size_t maxsub = 0;
    std::vector<std::vector<int> > closure_of;   // closure under moves of each subset (computed when expanded)
    for (size_t head = 0; head < ds.size(); head++) {
        D d = ds[head];
        if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
        std::vector<int> cl; stamp++;
        { std::vector<int> st = subsets[d.sub];
          if (mark.size() < cfgs.size() + 16) mark.resize(cfgs.size() * 2 + 1024, -1);
          for (int x : st) mark[x] = stamp;
          while (!st.empty()) { int x = st.back(); st.pop_back(); cl.push_back(x); ensure(x); if (mark.size() < cfgs.size() + 16) mark.resize(cfgs.size() * 2 + 1024, -1);
              std::vector<int> js = jsucc[x]; for (int y : js) if (mark[y] != stamp) { mark[y] = stamp; st.push_back(y); } } }
        for (int letter : LET) {
            int h = letter / 3 + 1, g = letter % 3;
            int r2 = step(d.lasth, d.r, h, g); if (!r2) continue;
            std::vector<int> ns;
            for (int x : cl) for (int j = 0; j <= MCAP; j++) { Cfg dd; Cfg cx = cfgs[x]; if (add_car(cx, h, g, j, dd)) ns.push_back(get_id(dd)); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            if (ns.size() > maxsub) maxsub = ns.size();
            int sub = get_subset(ns); int par = (d.par + h) & 1;
            long long k = dkey(sub, h, r2, par);
            auto it = dmap.find(k);
            if (it != dmap.end()) { trans[head * 6 + letter] = it->second; continue; }
            trans[head * 6 + letter] = (int)ds.size();
            dmap[k] = (int)ds.size(); ds.push_back({sub, h, r2, par});
        }
    }
    size_t nd = ds.size(); trans.resize(nd * 6, -1);
    // accepting states: even parity and some configuration of the set can be finished by moves
    std::vector<char> canfin(cfgs.size(), 0);
    {
        // all configurations seen have their move successors computed only if they were expanded; expand the rest
        for (size_t x = 0; x < cfgs.size(); x++) ensure((int)x);
        canfin.assign(cfgs.size(), 0);
        std::vector<std::vector<int> > pred(cfgs.size());
        for (size_t x = 0; x < cfgs.size(); x++) for (int y : jsucc[x]) pred[y].push_back((int)x);
        std::vector<int> st; for (size_t x = 0; x < cfgs.size(); x++) if (accepting(cfgs[x])) { canfin[x] = 1; st.push_back((int)x); }
        while (!st.empty()) { int x = st.back(); st.pop_back(); for (int y : pred[x]) if (!canfin[y]) { canfin[y] = 1; st.push_back(y); } }
    }
    std::vector<char> acc(nd, 0);
    for (size_t x = 0; x < nd; x++) if (ds[x].par == 0) for (int c : subsets[ds[x].sub]) if (canfin[c]) { acc[x] = 1; break; }
    printf("K=%d MCAP=%d JMAX=%d letters %s: configurations %zu, deterministic states %zu, largest subset %zu\n", KWIN, MCAP, JMAX, argv[4], cfgs.size(), nd, maxsub);
    // universal seams
    FILE *fo = outfile ? fopen(outfile, "w") : nullptr;
    int NL = (int)LET.size();
    for (int LU = 1; LU <= LUmax; LU++) for (int LS = 1; LS <= LSmax; LS++) {
        long long nuniv = 0, ncand = 0;
        std::vector<int> ui(LU, 0);
        while (true) {
            int q = 0; for (int i = 0; i < LU && q >= 0; i++) q = trans[(size_t)q * 6 + LET[ui[i]]];
            if (q >= 0) {
                std::vector<char> R(nd, 0); std::vector<int> st; R[q] = 1; st.push_back(q);
                while (!st.empty()) { int x = st.back(); st.pop_back(); for (int l : LET) { int y = trans[(size_t)x * 6 + l]; if (y >= 0 && !R[y]) { R[y] = 1; st.push_back(y); } } }
                std::vector<int> si(LS, 0);
                while (true) {
                    // junction sigma -> u must be tight and block-free
                    std::vector<int> f; for (int i = 0; i < LS; i++) f.push_back(LET[si[i]]); for (int i = 0; i < LU; i++) f.push_back(LET[ui[i]]);
                    bool okf = true;
                    for (size_t i = 0; i + 1 < f.size() && okf; i++) { int cur = f[i + 1], prev = f[i]; int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; if (!(g <= hp && hp <= g + h)) okf = false; }
                    for (size_t i = 0; i + 2 < f.size() && okf; i++) if (f[i + 1] % 3 == 0 && f[i + 2] % 3 == 0 && f[i] / 3 == f[i + 1] / 3 && f[i + 1] / 3 == f[i + 2] / 3) okf = false;
                    if (okf) {
                        long long app = 0, viol = 0;
                        for (size_t x = 0; x < nd; x++) if (R[x]) {
                            int y = (int)x; for (int i = 0; i < LS && y >= 0; i++) y = trans[(size_t)y * 6 + LET[si[i]]];
                            if (y < 0 || ds[y].par != 0) continue;
                            app++; if (!acc[y]) viol++;
                        }
                        if (app > 0) { ncand++; if (viol == 0) { nuniv++; if (fo) { for (int l : f) fprintf(fo, "%d", l); fprintf(fo, " %d\n", LS); } } }
                    }
                    int i = LS - 1; while (i >= 0 && si[i] == NL - 1) { si[i] = 0; i--; }
                    if (i < 0) break;
                    si[i]++;
                }
            }
            int i = LU - 1; while (i >= 0 && ui[i] == NL - 1) { ui[i] = 0; i--; }
            if (i < 0) break;
            ui[i]++;
        }
        printf("seams (last %d | first %d): %lld universal of %lld\n", LS, LU, nuniv, ncand);
    }
    if (fo) fclose(fo);
    // dump the automaton for other tools: states, transitions, accept
    {
        FILE *fa = fopen(dfafile, "w");
        if (fa) { fprintf(fa, "%zu\n", nd); for (size_t x = 0; x < nd; x++) { fprintf(fa, "%d %d", (int)acc[x], ds[x].par); for (int l = 0; l < 6; l++) fprintf(fa, " %d", trans[x * 6 + l]); fprintf(fa, "\n"); } fclose(fa); }
    }
    return 0;
}
