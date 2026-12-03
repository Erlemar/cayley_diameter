// One lap on exact codes, as an exact automaton over the tight alphabet, for every residue of b modulo 3.
//
// Letters: index (h-1)*3+g, h in {1,2}, g in {0,1,2}; consecutive letters tight (g <= h_prev <= g + h).
// A ring is read going left from an origin.  The lift is the minimal one: a left-mover has code 0 and a
// right-mover that skips h left-movers has code b - h.
//
// Configuration: the codes of the tokens of the list, the number m of stored zero triples in front of it, a flag
// "three zeros in a row were left behind" and the number of zeros left behind last.  A code is
//   0                      a token that never moves again unless something passes it
//   1 .. SMAX              a small code
//   b - off, with an allowance   a right-mover; off in OMIN..OMAX is kept exactly, b itself is not needed
// Codes are compared as integers; b - off is larger than every small code (this needs b >= OMAX + SMAX + 1).
//
// Moves (Lemma 1 and Lemma 2, so each is a real move with exactly these code changes):
//   ADD     the right-mover of the next letter enters in front with its gap of zeros plus 3j stored zeros; it hops
//           over the other m - j triples
//   RJUMP   a token jumps right over the next three; allowed if the length drops by 3, or by 1 when the jumper
//           and the one larger token it passes are right-movers with allowance left (both lose one)
//   LJUMP   a token jumps left over the three before it; allowed if the length drops by 3, or by 1 when the two
//           larger tokens it passes are right-movers with allowance left (both lose one)
//   STORE   three zeros together go to the store; the tokens on their left must be right-movers and hop
//   DROP    the rightmost token leaves the list when its code is divisible by 3
// A right-mover that skips h left-movers has allowance h.  So the number of moves that lower the length by 1 is
// at most e/2, the waste is at most e, and the word has at most ab/3 moves.
// Accept: all letters read, every code in the list divisible by 3, and three zeros in a row (stored, in the list,
// or left behind).  Then the sweep lemma sorts the lift.
//
// usage: lapcdfa BMOD KMOV LEFT LUmax LSmax outfile [scan_a=0] [scan_b=-1] [maxprint=0] [dumpfile] [BLOCKS=1]
//               [LMAX=14] [OMAX=11] [MCAP=2] [maxstates=3000000] [RSTR=0] [SMAX=3] [BUDG=0] [CMAX=6] [CINIT=0] [DOM=1]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
static int BMOD = 0, KMOV = 3, LEFT = 1, LMAX = 14, OMAX = 11, MCAP = 2, SMAX = 3, ALLOWBLK = 1, RSTR = 0, BUDG = 0, CMAX = 6;
// BUDG 1: instead of an allowance per right-mover, one credit counter: +h for every letter read (at most CMAX is
// kept), -2 for every move that lowers the length by 1.  The waste is then at most the sum of the skips read.
// RSTR 1: right jumps only by right-movers, left jumps only by tokens of code 0
// RSTR 2: also, a left jump passes (right-mover, anything, right-mover); the middle token is not 0 when the length
//         drops by 3 and is 0 when it drops by 1
static const int OMIN = -2;
typedef std::string Cfg;                 // tokens ..., last byte = m | pk << 2 | tz << 3
static inline bool isbig(unsigned char t) { return t >= 16; }
static inline int boff(unsigned char t) { return (t - 16) / 3 + OMIN; }
static inline int ballow(unsigned char t) { return (t - 16) % 3; }
static inline unsigned char mkbig(int off, int allow) { return (unsigned char)(16 + (off - OMIN) * 3 + allow); }
static inline int val(unsigned char t) { return isbig(t) ? 1000 - boff(t) : (int)t; }
// back from a value: false if out of range
static inline bool unval(int v, int allow, unsigned char &t) {
    if (v >= 500) { int off = 1000 - v; if (off < OMIN || off > OMAX) return false; t = mkbig(off, allow); return true; }
    if (v < 0 || v > SMAX) return false;
    t = (unsigned char)v; return true;
}
static inline bool div3(unsigned char t) { if (!isbig(t)) return t % 3 == 0; return (((BMOD - boff(t)) % 3) + 3) % 3 == 0; }
static inline int mof(unsigned char b) { return b & 3; }
static inline int pkof(unsigned char b) { return (b >> 2) & 1; }
static inline int tzof(unsigned char b) { return (b >> 3) & 3; }
static inline int crof(unsigned char b) { return (b >> 5) & 7; }
static inline unsigned char mklast(int m, int pk, int tz, int cr) { return (unsigned char)(m | (pk << 2) | (tz << 3) | (cr << 5)); }
static bool accepting(const Cfg &c) {
    int len = (int)c.size() - 1; unsigned char lb = (unsigned char)c[len];
    bool pk = mof(lb) >= 1 || pkof(lb); int run = 0;
    for (int i = 0; i < len; i++) { unsigned char t = (unsigned char)c[i]; if (!div3(t)) return false; if (t == 0) { run++; if (run >= 3) pk = true; } else run = 0; }
    return pk;
}
static void moves(const Cfg &c, std::vector<Cfg> &out) {
    int len = (int)c.size() - 1; unsigned char lb = (unsigned char)c[len]; int m = mof(lb), pk = pkof(lb), tz = tzof(lb), cr = crof(lb);
    // DROP
    if (len > 0) {
        unsigned char t = (unsigned char)c[len - 1];
        if (div3(t)) {
            int ntz = (t == 0) ? tz + 1 : 0; int npk = pk; if (ntz >= 3) { npk = 1; ntz = 0; } if (npk) ntz = 0;
            Cfg d = c.substr(0, len - 1); d.push_back((char)mklast(m, npk, ntz, cr)); out.push_back(d);
        }
    }
    for (int p = 0; p + 3 < len; p++) {
        unsigned char tk[4]; for (int i = 0; i < 4; i++) tk[i] = (unsigned char)c[p + i];
        // right jump of tk[0]
        if (RSTR ? isbig(tk[0]) : tk[0] != 0) {
            int u = val(tk[0]); int w[3] = {val(tk[1]), val(tk[2]), val(tk[3])}; int d = 0, asc = -1;
            for (int i = 0; i < 3; i++) { if (u > w[i]) { u -= 1; d -= 1; } else { w[i] += 1; d += 1; asc = i; } }
            bool ok = false; int al[4] = {isbig(tk[0]) ? ballow(tk[0]) : 0, isbig(tk[1]) ? ballow(tk[1]) : 0, isbig(tk[2]) ? ballow(tk[2]) : 0, isbig(tk[3]) ? ballow(tk[3]) : 0};
            if (d == -3) ok = true;
            else if (d == -1) {
                if (BUDG) { if (isbig(tk[0]) && isbig(tk[1 + asc]) && cr >= 2) ok = true; }
                else if (isbig(tk[0]) && isbig(tk[1 + asc]) && al[0] > 0 && al[1 + asc] > 0) { ok = true; al[0]--; al[1 + asc]--; }
            }
            if (ok) {
                unsigned char n0, n1, n2, n3;
                if (unval(w[0], al[1], n0) && unval(w[1], al[2], n1) && unval(w[2], al[3], n2) && unval(u, al[0], n3)) {
                    Cfg dd = c; dd[p] = (char)n0; dd[p + 1] = (char)n1; dd[p + 2] = (char)n2; dd[p + 3] = (char)n3;
                    if (BUDG && d == -1) dd[len] = (char)mklast(m, pk, tz, cr - 2);
                    out.push_back(dd);
                }
            }
        }
        // left jump of tk[3]
        if (LEFT && (!RSTR || tk[3] == 0) && (RSTR < 2 || (isbig(tk[0]) && isbig(tk[2])))) {
            int v = val(tk[3]); int w[3] = {val(tk[2]), val(tk[1]), val(tk[0])}; int d = 0; bool desc[3] = {false, false, false};
            for (int i = 0; i < 3; i++) { if (w[i] > v) { w[i] -= 1; d -= 1; desc[i] = true; } else { v += 1; d += 1; } }
            int al[4] = {isbig(tk[0]) ? ballow(tk[0]) : 0, isbig(tk[1]) ? ballow(tk[1]) : 0, isbig(tk[2]) ? ballow(tk[2]) : 0, isbig(tk[3]) ? ballow(tk[3]) : 0};
            bool ok = false;
            if (d == -3) ok = (RSTR < 2 || tk[1] != 0);
            else if (d == -1) {
                ok = (RSTR < 2 || tk[1] == 0);
                if (BUDG) { if (cr < 2) ok = false; for (int i = 0; i < 3; i++) if (desc[i] && !isbig(tk[2 - i])) ok = false; }
                else for (int i = 0; i < 3; i++) if (desc[i]) { int idx = 2 - i; if (!isbig(tk[idx]) || al[idx] <= 0) ok = false; else al[idx]--; }
            }
            if (ok) {
                unsigned char n0, n1, n2, n3;
                // new order: jumper first, then the old tokens 0, 1, 2
                if (unval(v, al[3], n0) && unval(w[2], al[0], n1) && unval(w[1], al[1], n2) && unval(w[0], al[2], n3)) {
                    Cfg dd = c; dd[p] = (char)n0; dd[p + 1] = (char)n1; dd[p + 2] = (char)n2; dd[p + 3] = (char)n3;
                    if (BUDG && d == -1) dd[len] = (char)mklast(m, pk, tz, cr - 2);
                    out.push_back(dd);
                }
            }
        }
    }
    // STORE: the first run of three zeros with only right-movers on its left
    if (m < MCAP) {
        for (int i = 0; i + 2 < len; i++) {
            if (c[i] == 0 && c[i + 1] == 0 && c[i + 2] == 0) {
                bool ok = true; Cfg d = c;
                for (int q = 0; q < i && ok; q++) { unsigned char t = (unsigned char)c[q]; if (!isbig(t) || boff(t) + 3 > OMAX) ok = false; else d[q] = (char)mkbig(boff(t) + 3, ballow(t)); }
                if (ok) { d.erase(i, 3); d[d.size() - 1] = (char)mklast(m + 1, pk, tz, cr); out.push_back(d); }
                break;
            }
            if (!isbig((unsigned char)c[i])) { if (c[i] != 0) break; }
        }
    }
}
// the right-mover of a letter enters: skip h, gap g, j stored triples released
static bool add_letter(const Cfg &c, int h, int g, int j, Cfg &d) {
    int len = (int)c.size() - 1; unsigned char lb = (unsigned char)c[len]; int m = mof(lb);
    if (j > m) return false;
    int off = h + 3 * (m - j); if (off > OMAX) return false;
    int nbig = 0; for (int i = 0; i < len; i++) if (isbig((unsigned char)c[i])) nbig++;
    if (nbig >= KMOV) return false;
    if (1 + g + 3 * j + len > LMAX) return false;
    int cr2 = BUDG ? std::min(CMAX, crof(lb) + h) : 0;
    d.clear(); d.push_back((char)mkbig(off, BUDG ? 0 : h));
    for (int i = 0; i < g + 3 * j; i++) d.push_back((char)0);
    d.append(c, 0, len); d.push_back((char)mklast(m - j, pkof(lb), tzof(lb), cr2));
    return true;
}
static std::unordered_map<std::string, int> cfg_id; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > jsucc; static std::vector<char> jdone;
static std::vector<std::vector<int> > addsucc;      // per configuration and letter: the configurations after ADD (all j)
static std::vector<char> adddone; static std::vector<char> accmemo;
// domination: two configurations with the same tokens and the same store are comparable by (credit, packet rank);
// more credit and a better packet rank can do everything the other can, so only the maximal ones are kept in a set
static int DOM = 1;
static std::unordered_map<std::string, int> rest_id; static std::vector<int> cfg_rest; static std::vector<unsigned char> cfg_cr, cfg_pr, cfg_z;
// DOM 2: also, with the same tokens up to trailing zeros: more trailing zeros still in the list and at least as many
// zeros at the boundary in all (a packet counts as infinitely many) can do everything the other can (it may drop them)
static int get_id(const Cfg &c) {
    auto it = cfg_id.find(c); if (it != cfg_id.end()) return it->second;
    int id = (int)cfgs.size(); cfg_id[c] = id; cfgs.push_back(c); jsucc.emplace_back(); jdone.push_back(0);
    for (int l = 0; l < 6; l++) addsucc.emplace_back(); adddone.push_back(0); accmemo.push_back(0);
    { unsigned char lb = (unsigned char)c[c.size() - 1]; std::string r = c.substr(0, c.size() - 1); int z = 0;
      if (DOM >= 2) { while (!r.empty() && r[r.size() - 1] == 0) { r.pop_back(); z++; } }
      r.push_back((char)mof(lb));
      auto it2 = rest_id.find(r); int rid; if (it2 == rest_id.end()) { rid = (int)rest_id.size(); rest_id[r] = rid; } else rid = it2->second;
      int tot = pkof(lb) ? 200 : tzof(lb) + z;
      cfg_rest.push_back(rid); cfg_cr.push_back((unsigned char)crof(lb)); cfg_pr.push_back((unsigned char)tot); cfg_z.push_back((unsigned char)z); }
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
static void ensure_add(int x) {
    if (adddone[x]) return;
    adddone[x] = 1;
    Cfg cx = cfgs[x];
    for (int letter = 0; letter < 6; letter++) {
        int h = letter / 3 + 1, g = letter % 3; std::vector<int> v;
        for (int j = 0; j <= MCAP; j++) { Cfg dd; if (add_letter(cx, h, g, j, dd)) v.push_back(get_id(dd)); }
        addsucc[(size_t)x * 6 + letter] = v;
    }
}
// keep only the configurations that are not dominated
static void prune(std::vector<int> &v) {
    if (!DOM || v.size() < 2) return;
    std::sort(v.begin(), v.end(), [](int a, int b) { if (cfg_rest[a] != cfg_rest[b]) return cfg_rest[a] < cfg_rest[b]; if (cfg_cr[a] != cfg_cr[b]) return cfg_cr[a] > cfg_cr[b]; if (cfg_z[a] != cfg_z[b]) return cfg_z[a] > cfg_z[b]; return cfg_pr[a] > cfg_pr[b]; });
    std::vector<int> out; size_t i = 0;
    while (i < v.size()) {
        size_t j = i; size_t first = out.size();
        while (j < v.size() && cfg_rest[v[j]] == cfg_rest[v[i]]) {
            int x = v[j]; bool dom = false;
            for (size_t k = first; k < out.size() && !dom; k++) { int y = out[k]; if (cfg_cr[y] >= cfg_cr[x] && cfg_z[y] >= cfg_z[x] && cfg_pr[y] >= cfg_pr[x]) dom = true; }
            if (!dom) out.push_back(x);
            j++;
        }
        i = j;
    }
    v.swap(out);
}
static inline bool acc_cfg(int x) { if (!accmemo[x]) accmemo[x] = accepting(cfgs[x]) ? 1 : 2; return accmemo[x] == 1; }
static inline int step(int lasth, int r, int h, int g) {
    if (lasth == 0) return 1;
    if (!(g <= lasth && lasth <= g + h)) return 0;
    if (g == 0 && h == lasth) { if (r >= 2) return ALLOWBLK ? 2 : 0; return r + 1; }
    return 1;
}
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static inline bool block3(int a, int b, int c) { return !ALLOWBLK && b % 3 == 0 && c % 3 == 0 && a / 3 == b / 3 && b / 3 == c / 3; }
int main(int argc, char **argv) {
    BMOD = atoi(argv[1]); KMOV = atoi(argv[2]); LEFT = atoi(argv[3]);
    int LUmax = atoi(argv[4]), LSmax = atoi(argv[5]); const char *outfile = argv[6];
    int SA = argc > 7 ? atoi(argv[7]) : 0, SB = argc > 8 ? atoi(argv[8]) : -1; long long maxprint = argc > 9 ? atoll(argv[9]) : 0;
    const char *dumpfile = (argc > 10 && strcmp(argv[10], "-") != 0) ? argv[10] : nullptr;
    if (argc > 11) ALLOWBLK = atoi(argv[11]);
    if (argc > 12) LMAX = atoi(argv[12]);
    if (argc > 13) OMAX = atoi(argv[13]);
    if (argc > 14) MCAP = atoi(argv[14]);
    size_t maxstates = argc > 15 ? (size_t)atoll(argv[15]) : 3000000;
    if (argc > 16) RSTR = atoi(argv[16]);
    if (argc > 17) SMAX = atoi(argv[17]);
    if (argc > 18) BUDG = atoi(argv[18]);
    if (argc > 19) CMAX = atoi(argv[19]);
    int CINIT = argc > 20 ? atoi(argv[20]) : 0;
    if (argc > 21) DOM = atoi(argv[21]);     // credit at the start (the constant delta of the budget)
    std::unordered_multimap<unsigned long long, int> subset_id; std::vector<std::vector<int> > subsets;
    auto get_subset = [&](std::vector<int> &v) {
        unsigned long long hsh = 1469598103934665603ULL; for (int x : v) { hsh ^= (unsigned long long)(unsigned)x; hsh *= 1099511628211ULL; hsh ^= hsh >> 31; }
        auto rg = subset_id.equal_range(hsh);
        for (auto it = rg.first; it != rg.second; ++it) if (subsets[it->second] == v) return it->second;
        int id = (int)subsets.size(); subset_id.insert(std::make_pair(hsh, id)); subsets.push_back(v); subsets.back().shrink_to_fit();
        return id;
    };
    struct D { int sub, lasth, r; };
    std::vector<D> ds; std::unordered_map<long long, int> dmap; std::vector<int> trans; std::vector<char> acc;
    auto dkey = [&](int sub, int lasth, int r) { return ((long long)sub * 3 + lasth) * 3 + r; };
    auto get_state = [&](int sub, int lasth, int r) {
        long long k = dkey(sub, lasth, r); auto it = dmap.find(k); if (it != dmap.end()) return it->second;
        int id = (int)ds.size(); dmap[k] = id; ds.push_back({sub, lasth, r}); return id;
    };
    { Cfg c; c.push_back((char)mklast(0, 0, 0, BUDG ? CINIT : 0)); std::vector<int> v; v.push_back(get_id(c)); int sub = get_subset(v); get_state(sub, 0, 0); }
    std::vector<int> mark; int stamp = 0; size_t maxsub = 0; unsigned long long sumsub = 0; bool capped = false;
    for (size_t head = 0; head < ds.size(); head++) {
        D d = ds[head];
        if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
        std::vector<int> cl; stamp++;
        { std::vector<int> st = subsets[d.sub];
          if (mark.size() < cfgs.size() + 16) mark.resize(cfgs.size() * 2 + 1024, -1);
          for (int x : st) mark[x] = stamp;
          while (!st.empty()) { int x = st.back(); st.pop_back(); cl.push_back(x); ensure(x); if (mark.size() < cfgs.size() + 16) mark.resize(cfgs.size() * 2 + 1024, -1);
              const std::vector<int> &js = jsucc[x]; for (int y : js) if (mark[y] != stamp) { mark[y] = stamp; st.push_back(y); } } }
        { char ap = 0; for (int x : cl) if (acc_cfg(x)) { ap = 1; break; } acc.push_back(ap); }
        for (int x : cl) ensure_add(x);
        if (ds.size() > maxstates) { capped = true; continue; }
        for (int letter = 0; letter < 6; letter++) {
            int h = letter / 3 + 1, g = letter % 3;
            int r2 = step(d.lasth, d.r, h, g); if (!r2) continue;
            std::vector<int> ns;
            for (int x : cl) { const std::vector<int> &v = addsucc[(size_t)x * 6 + letter]; ns.insert(ns.end(), v.begin(), v.end()); }
            std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
            prune(ns); std::sort(ns.begin(), ns.end());
            if (ns.size() > maxsub) maxsub = ns.size();
            size_t before = subsets.size();
            int sub = get_subset(ns); if (subsets.size() > before) sumsub += ns.size();
            int t = get_state(sub, h, r2);
            if (trans.size() < (head + 1) * 6) trans.resize((head + 1) * 6, -1);
            trans[head * 6 + letter] = t;
        }
        if ((head & 0x1FFF) == 0x1FFF) { fprintf(stderr, "  states %zu / %zu, configurations %zu, subset entries %llu\n", head, ds.size(), cfgs.size(), sumsub); }
    }
    size_t nd = ds.size(); trans.resize(nd * 6, -1); acc.resize(nd, 0);
    printf("BMOD=%d KMOV=%d LEFT=%d LMAX=%d OMAX=%d MCAP=%d BLOCKS=%d: configurations %zu, deterministic states %zu%s, largest subset %zu, subset entries %llu\n", BMOD, KMOV, LEFT, LMAX, OMAX, MCAP, ALLOWBLK, cfgs.size(), nd, capped ? " (CAPPED)" : "", maxsub, sumsub); fflush(stdout);
    if (capped) return 2;
    if (dumpfile) {
        FILE *fd = fopen(dumpfile, "wb");
        int hdr[4] = {(int)nd, 1, 0, 0}; fwrite(hdr, sizeof(int), 4, fd);
        for (size_t x = 0; x < nd; x++) { int rec[9] = {0, ds[x].lasth, ds[x].r, trans[x * 6], trans[x * 6 + 1], trans[x * 6 + 2], trans[x * 6 + 3], trans[x * 6 + 4], trans[x * 6 + 5]}; fwrite(rec, sizeof(int), 9, fd); }
        fwrite(acc.data(), 1, nd, fd);
        int ng = 0; fwrite(&ng, sizeof(int), 1, fd);
        fclose(fd);
        printf("dump written: %s\n", dumpfile); fflush(stdout);
    }
    if (SA > 0) {
        int A = SA; std::vector<int> w(A, 0); long long total = 0, fail = 0, printed = 0; std::vector<long long> hist(A + 1, 0);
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
            int sg = 0; for (int i = 0; i < A; i++) sg += w[i] % 3;
            if (((sg % 3) + 3) % 3 != BMOD) continue;
            if (SB >= 0 && sg != SB) continue;
            bool canon = true;
            for (int r = 1; r < A && canon; r++) { int cmp = 0; for (int i = 0; i < A && !cmp; i++) { int x = w[(r + i) % A], y = w[i]; if (x != y) cmp = x < y ? -1 : 1; } if (cmp < 0) canon = false; }
            if (!canon) continue;
            total++;
            int good = 0;
            for (int r = 0; r < A; r++) { int q = 0; for (int i = 0; i < A && q >= 0; i++) q = trans[(size_t)q * 6 + w[(r + i) % A]]; if (q >= 0 && acc[q]) good++; }
            hist[good]++;
            if (!good) { fail++; if (printed < maxprint) { printed++; printf("  no origin:"); for (int i = 0; i < A; i++) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3); printf("   (b=%d)\n", sg); } }
        }
        printf("a=%d b=%d: rings %lld, without an accepted origin %lld\n", A, SB, total, fail);
        printf("  accepted origins -> rings:"); for (int kk = 0; kk <= A; kk++) if (hist[kk]) printf(" %d:%lld", kk, hist[kk]); printf("\n"); fflush(stdout);
    }
    if (LUmax >= 1 && LSmax >= 1) {
        std::vector<int> rhead(nd + 1, 0), redge;
        { for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) rhead[y + 1]++; }
          for (size_t x = 0; x < nd; x++) rhead[x + 1] += rhead[x];
          redge.resize(rhead[nd]); std::vector<int> fillp(rhead.begin(), rhead.end() - 1);
          for (size_t x = 0; x < nd; x++) for (int l = 0; l < 6; l++) { int y = trans[x * 6 + l]; if (y >= 0) redge[fillp[y]++] = (int)x; } }
        struct U { std::vector<int> w; int q; };
        std::vector<U> us;
        for (int LU = 1; LU <= LUmax; LU++) {
            std::vector<int> ui(LU, 0);
            while (true) {
                bool ok = true; for (int i = 0; i + 1 < LU && ok; i++) if (!tightL(ui[i], ui[i + 1])) ok = false;
                for (int i = 0; i + 2 < LU && ok; i++) if (block3(ui[i], ui[i + 1], ui[i + 2])) ok = false;
                if (ok) { int q = 0; for (int i = 0; i < LU && q >= 0; i++) q = trans[(size_t)q * 6 + ui[i]]; if (q >= 0) { U u; u.w = ui; u.q = q; us.push_back(u); } }
                int i = LU - 1; while (i >= 0 && ui[i] == 5) { ui[i] = 0; i--; }
                if (i < 0) break;
                ui[i]++;
            }
        }
        FILE *fo = fopen(outfile, "w");
        struct Fac { unsigned long long code; unsigned char len, ls; };
        std::vector<Fac> facs;
        std::map<std::pair<int, int>, std::pair<long long, long long> > stat;
        std::vector<char> cogood(nd), cobad(nd); std::vector<int> stq;
        for (int LS = 1; LS <= LSmax; LS++) {
            std::vector<int> si(LS, 0);
            while (true) {
                bool oks = true; for (int i = 0; i + 1 < LS && oks; i++) if (!tightL(si[i], si[i + 1])) oks = false;
                for (int i = 0; i + 2 < LS && oks; i++) if (block3(si[i], si[i + 1], si[i + 2])) oks = false;
                if (oks) {
                    std::vector<int> img(nd);
                    for (size_t x = 0; x < nd; x++) { int y = (int)x; for (int i = 0; i < LS && y >= 0; i++) y = trans[(size_t)y * 6 + si[i]]; img[x] = y; }
                    std::fill(cogood.begin(), cogood.end(), 0); stq.clear();
                    for (size_t x = 0; x < nd; x++) if (img[x] >= 0) { cogood[x] = 1; stq.push_back((int)x); }
                    while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!cogood[y]) { cogood[y] = 1; stq.push_back(y); } } }
                    std::fill(cobad.begin(), cobad.end(), 0); stq.clear();
                    for (size_t x = 0; x < nd; x++) if (img[x] >= 0 && !acc[img[x]]) { cobad[x] = 1; stq.push_back((int)x); }
                    while (!stq.empty()) { int x = stq.back(); stq.pop_back(); for (int e = rhead[x]; e < rhead[x + 1]; e++) { int y = redge[e]; if (!cobad[y]) { cobad[y] = 1; stq.push_back(y); } } }
                    for (const U &u : us) {
                        int LU = (int)u.w.size();
                        std::vector<int> f(si); f.insert(f.end(), u.w.begin(), u.w.end());
                        bool okf = true; for (size_t i = 0; i + 1 < f.size() && okf; i++) if (!tightL(f[i], f[i + 1])) okf = false;
                        for (size_t i = 0; i + 2 < f.size() && okf; i++) if (block3(f[i], f[i + 1], f[i + 2])) okf = false;
                        if (!okf || !cogood[u.q]) continue;
                        auto &s2 = stat[std::make_pair(LS, LU)]; s2.second++;
                        if (!cobad[u.q]) { s2.first++; unsigned long long cd = 0; for (int l : f) cd = cd * 6 + l; Fac fc; fc.code = cd; fc.len = (unsigned char)f.size(); fc.ls = (unsigned char)LS; facs.push_back(fc); }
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
