// Sliding-window automaton for start phases on tight rings (right jumps only, potential rule), wall mode.
//
// The ring word is read one right-mover ("car") at a time, going LEFT from an origin: letter (h, g), h in {1,2} the
// number of left-movers the car skips, g in {0,1,2} the number of left-movers between it and the previous car (the
// one on its right).  Tightness: g <= h_prev <= g + h.
// A configuration is the list of tracked tokens from the newest car to the right, up to a wall:
//    L, or a car with need (code mod 3), number of jumps made, offset (0 = newest car; larger offset = older car =
//    larger target).  The K newest cars may jump (at most JMAX times each):
//       perfect : the next three tokens are left-movers or newer cars             -> no need changes
//       type (a): exactly one of the next three is an older car, both are needy   -> both needs + 1 (mod 3)
// Tokens that no present or future car can reach are forgotten (a needy car there kills the configuration).
// Accept at the end: all needs 0 and three consecutive left-movers somewhere (tracked or forgotten).
// Subset construction over all tight words; prints the number of configurations and DFA states and the shortest
// rejected words of even total h.
// usage: ringdfa K JMAX [maxdfa] [minb]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
static int K, JMAX; static const int OFFMAX = 20;
typedef std::string Cfg;                 // tokens ..., last byte = flags (q | P << 2)
static inline unsigned char mk(int need, int jumps, int off) { return (unsigned char)(1 + need + 3 * jumps + 3 * (JMAX + 1) * off); }
static inline bool isL(unsigned char t) { return t == 0; }
static inline int need_of(unsigned char t) { return (t - 1) % 3; }
static inline int jumps_of(unsigned char t) { return ((t - 1) / 3) % (JMAX + 1); }
static inline int off_of(unsigned char t) { return (t - 1) / (3 * (JMAX + 1)); }
// forget unreachable tokens; returns false if the configuration is dead
static bool normalize(Cfg &c) {
    int len = (int)c.size() - 1; unsigned char fl = (unsigned char)c[len];
    int q = fl & 3, P = (fl >> 2) & 1;
    int R = 3 * JMAX - 1;
    for (int p = 0; p < len; p++) { unsigned char t = (unsigned char)c[p]; if (!isL(t) && off_of(t) < K) { int r = p + 3 * (JMAX - jumps_of(t)); if (r > R) R = r; } }
    while (len - 1 > R) {
        unsigned char t = (unsigned char)c[len - 1];
        if (isL(t)) { q++; if (q >= 3) { P = 1; q = 2; } }
        else { if (need_of(t) != 0) return false; q = 0; }
        len--;
    }
    c.resize(len); c.push_back((char)(q | (P << 2)));
    return true;
}
static bool accepting(const Cfg &c) {
    int len = (int)c.size() - 1; unsigned char fl = (unsigned char)c[len];
    int q = fl & 3, P = (fl >> 2) & 1;
    int run = 0; bool pk = P;
    for (int p = 0; p < len; p++) { unsigned char t = (unsigned char)c[p]; if (isL(t)) { run++; if (run >= 3) pk = true; } else { if (need_of(t) != 0) return false; run = 0; } }
    if (run + q >= 3) pk = true;
    return pk;
}
static void moves(const Cfg &c, std::vector<Cfg> &out) {
    int len = (int)c.size() - 1;
    for (int p = 0; p + 3 < len; p++) {
        unsigned char t = (unsigned char)c[p];
        if (isL(t)) continue;
        int off = off_of(t), jm = jumps_of(t), nd = need_of(t);
        if (off >= K || jm >= JMAX) continue;
        int larger = 0, which = -1;
        for (int i = 1; i <= 3; i++) { unsigned char u = (unsigned char)c[p + i]; if (!isL(u) && off_of(u) > off) { larger++; which = i; } }
        if (larger >= 2) continue;
        unsigned char w[4];
        for (int i = 1; i <= 3; i++) w[i] = (unsigned char)c[p + i];
        unsigned char jumper;
        if (larger == 0) jumper = mk(nd, jm + 1, off);
        else {
            unsigned char u = w[which];
            if (nd == 0 || need_of(u) == 0) continue;
            w[which] = mk((need_of(u) + 1) % 3, jumps_of(u), off_of(u));
            jumper = mk((nd + 1) % 3, jm + 1, off);
        }
        Cfg d = c;
        d[p] = (char)w[1]; d[p + 1] = (char)w[2]; d[p + 2] = (char)w[3]; d[p + 3] = (char)jumper;
        if (normalize(d)) out.push_back(d);
    }
}
static bool add_car(const Cfg &c, int h, int g, Cfg &d) {
    int len = (int)c.size() - 1;
    d.clear();
    d.push_back((char)mk((3 - h) % 3, 0, 0));
    for (int i = 0; i < g; i++) d.push_back((char)0);
    for (int p = 0; p < len; p++) {
        unsigned char t = (unsigned char)c[p];
        if (isL(t)) d.push_back((char)0);
        else { int off = off_of(t) + 1; if (off > OFFMAX) return false; d.push_back((char)mk(need_of(t), jumps_of(t), off)); }
    }
    d.push_back(c[len]);
    return normalize(d);
}
static std::unordered_map<std::string, int> cfg_id; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > closure_cache; static std::vector<char> closure_done;
static std::vector<int> next_cache;       // [cfg * 6 + letter] = cfg id, -1 dead, -2 unknown
static std::vector<char> acc_cache;
static int get_id(const Cfg &c) {
    auto it = cfg_id.find(c); if (it != cfg_id.end()) return it->second;
    int id = (int)cfgs.size(); cfg_id[c] = id; cfgs.push_back(c);
    closure_cache.emplace_back(); closure_done.push_back(0); for (int i = 0; i < 6; i++) next_cache.push_back(-2); acc_cache.push_back(accepting(c) ? 1 : 0);
    return id;
}
static std::vector<int> closure(int id) {
    if (closure_done[id]) return closure_cache[id];
    std::vector<int> res; std::vector<int> stack; std::unordered_map<int, char> seen;
    stack.push_back(id); seen[id] = 1;
    while (!stack.empty()) {
        int x = stack.back(); stack.pop_back(); res.push_back(x);
        std::vector<Cfg> out; Cfg cx = cfgs[x]; moves(cx, out);
        for (auto &d : out) { int y = get_id(d); if (!seen.count(y)) { seen[y] = 1; stack.push_back(y); } }
    }
    std::sort(res.begin(), res.end());
    closure_cache[id] = res; closure_done[id] = 1;
    return res;
}
int main(int argc, char **argv) {
    K = atoi(argv[1]); JMAX = atoi(argv[2]); size_t maxdfa = argc > 3 ? (size_t)atoll(argv[3]) : 200000; int minb = argc > 4 ? atoi(argv[4]) : 12;
    Cfg start; start.push_back((char)0);          // no tokens, flags 0
    int sid = get_id(start);
    struct DState { int subset; int lasth, par, bb; int parent; int letter; };
    std::unordered_map<std::string, int> subset_id; std::vector<std::vector<int> > subsets; std::vector<char> subset_acc;
    auto get_subset = [&](std::vector<int> &v) {
        std::string key((const char *)v.data(), v.size() * sizeof(int));
        auto it = subset_id.find(key); if (it != subset_id.end()) return it->second;
        int id = (int)subsets.size(); subset_id[key] = id; subsets.push_back(v);
        char acc = 0; for (int x : v) if (acc_cache[x]) { acc = 1; break; }
        subset_acc.push_back(acc);
        return id;
    };
    std::vector<int> s0 = closure(sid); int ss0 = get_subset(s0);
    std::vector<DState> dstates; std::unordered_map<long long, int> dmap;
    auto dkey = [&](int subset, int lasth, int par, int bb) { return ((long long)subset * 3 + lasth) * 2 * 64 + par * 64 + bb; };
    dstates.push_back({ss0, 0, 0, 0, -1, -1}); dmap[dkey(ss0, 0, 0, 0)] = 0;
    long long rejected = 0; int shown = 0; size_t maxsub = 0;
    for (size_t head = 0; head < dstates.size(); head++) {
        DState ds = dstates[head];
        if (dstates.size() > maxdfa) { printf("DFA limit reached\n"); break; }
        for (int h = 1; h <= 2; h++) for (int g = 0; g <= 2; g++) {
            if (ds.lasth != 0 && !(g <= ds.lasth && ds.lasth <= g + h)) continue;
            int letter = (h - 1) * 3 + g;
            std::vector<int> nxt;
            std::vector<int> cur = subsets[ds.subset];
            for (int x : cur) {
                if (next_cache[(size_t)x * 6 + letter] == -2) { Cfg d; Cfg cx = cfgs[x]; int v = add_car(cx, h, g, d) ? get_id(d) : -1; next_cache[(size_t)x * 6 + letter] = v; }
                int y = next_cache[(size_t)x * 6 + letter];
                if (y < 0) continue;
                std::vector<int> cl = closure(y);
                nxt.insert(nxt.end(), cl.begin(), cl.end());
            }
            std::sort(nxt.begin(), nxt.end()); nxt.erase(std::unique(nxt.begin(), nxt.end()), nxt.end());
            if (nxt.size() > maxsub) maxsub = nxt.size();
            int sub = get_subset(nxt);
            int par = (ds.par + h) & 1, bb = std::min(ds.bb + g, minb);
            long long key = dkey(sub, h, par, bb);
            if (dmap.count(key)) continue;
            int id = (int)dstates.size(); dmap[key] = id; dstates.push_back({sub, h, par, bb, (int)head, letter});
            if (par == 0 && bb >= minb && !subset_acc[sub]) {
                rejected++;
                if (shown < 15) {
                    shown++; std::vector<int> w; for (int x = id; dstates[x].parent >= 0; x = dstates[x].parent) w.push_back(dstates[x].letter);
                    printf("  rejected (cars %d, read right to left):", (int)w.size());
                    for (int i = (int)w.size() - 1; i >= 0; i--) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3);
                    printf("\n");
                }
            }
        }
    }
    printf("K=%d JMAX=%d: configurations %zu, subsets %zu (largest %zu), DFA states %zu, rejecting even states with b>=%d: %lld\n",
           K, JMAX, cfgs.size(), subsets.size(), maxsub, dstates.size(), minb, rejected);
    return 0;
}
