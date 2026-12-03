// Safety game for start phases on tight rings (right jumps only, potential rule), wall mode, block-free words.
//
// Ring word: one right-mover ("car") per letter (h, g), read going LEFT from an origin.  h in {1,2} = number of
// left-movers the car skips, g in {0,1,2} = number of left-movers between the car and the previous car (on its
// right).  Tightness: g <= h_prev <= g + h.  Block-free: no three consecutive cars that are adjacent (g = 0 twice)
// and have the same h (such a triple is a rigid block and is removed by the block insertion lemma instead).
//
// Configuration: tracked tokens from the newest car to the right, then a wall.
//    L | active car (offset 0..K-1, need = code mod 3, jumps made) | retired car (need)
// The K newest cars are active.  Moves of an active car with fewer than JMAX jumps:
//    perfect : the next three tracked tokens are left-movers or newer cars
//    type (a): exactly one of them is an older car, and that car and the jumper are needy; both needs + 1 mod 3
// Tokens beyond the reach of all present and future cars are forgotten; a needy car there kills the configuration.
// Final condition: all needs 0 and three consecutive left-movers somewhere.
//
// Game: the controller makes moves, then the next letter arrives (the controller may look at it first), and so
// on.  The word may end only after the letter e, with even sum of h.  SAFE(e) = largest set of positions
// (configuration, last letter, run flag, parity) such that
//    if the word may end here, a final configuration is reachable by moves alone, and
//    for every admissible next letter some sequence of moves leads to a configuration whose successor is SAFE.
// A word u is GOOD for e if the controller can reach a SAFE(e) position by reading u from the empty configuration
// (the wall is then the car with letter e).  A ring that contains, in reading order, the letter e followed by a
// good word has a start phase.  The program lists the words without a good prefix.
//
// usage: ringgame K JMAX [maxlen] [maxcfg] [blockfree=1]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
static int K, JMAX, BLOCKFREE = 1, NOPACKET = 0;
typedef std::string Cfg;                 // tokens ..., last byte = flags (q | P << 2)
static inline unsigned char mk(int need, int jumps, int off) { return (unsigned char)(1 + need + 3 * jumps + 3 * (JMAX + 1) * off); }
static inline bool isL(unsigned char t) { return t == 0; }
static inline int need_of(unsigned char t) { return (t - 1) % 3; }
static inline int jumps_of(unsigned char t) { return ((t - 1) / 3) % (JMAX + 1); }
static inline int off_of(unsigned char t) { return (t - 1) / (3 * (JMAX + 1)); }
static bool normalize(Cfg &c) {
    int len = (int)c.size() - 1; unsigned char fl = (unsigned char)c[len];
    int q = fl & 3, P = (fl >> 2) & 1;
    int R = 3 * JMAX - 1;
    for (int p = 0; p < len; p++) {
        unsigned char t = (unsigned char)c[p];
        if (isL(t)) continue;
        if (off_of(t) >= K) c[p] = (char)mk(need_of(t), 0, K);
        else { int r = p + 3 * (JMAX - jumps_of(t)); if (r > R) R = r; }
    }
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
    return pk || NOPACKET;
}
static void moves(const Cfg &c, std::vector<Cfg> &out) {
    int len = (int)c.size() - 1;
    for (int p = 0; p + 3 < len; p++) {
        unsigned char t = (unsigned char)c[p];
        if (isL(t)) continue;
        int off = off_of(t), jm = jumps_of(t), nd = need_of(t);
        if (off >= K || jm >= JMAX) continue;
        int larger = 0, which = -1;
        unsigned char w[4];
        for (int i = 1; i <= 3; i++) { w[i] = (unsigned char)c[p + i]; if (!isL(w[i]) && off_of(w[i]) > off) { larger++; which = i; } }
        if (larger >= 2) continue;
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
        else { int off = off_of(t) + 1; if (off > K) off = K; d.push_back((char)mk(need_of(t), off >= K ? 0 : jumps_of(t), off)); }
    }
    d.push_back(c[len]);
    return normalize(d);
}
static std::unordered_map<std::string, int> cfg_id; static std::vector<Cfg> cfgs;
static std::vector<std::vector<int> > jsucc, jpred;
static std::vector<int> nxt;              // [cfg * 6 + letter], -1 dead, -2 not computed
static std::vector<unsigned char> cmask;  // bit 0: no car yet; bit 1 + (lasth-1)*2 + (r-1): last h and run length r
static int get_id(const Cfg &c) {
    auto it = cfg_id.find(c); if (it != cfg_id.end()) return it->second;
    int id = (int)cfgs.size(); cfg_id[c] = id; cfgs.push_back(c);
    jsucc.emplace_back(); jpred.emplace_back(); for (int i = 0; i < 6; i++) nxt.push_back(-2); cmask.push_back(0);
    return id;
}
// class of a position: lasth in {1,2}, r in {1,2}  ->  (lasth-1)*2 + (r-1);  -1 = no car yet
// returns the new run length (1 or 2), or 0 if the letter (h, g) is not admissible after class (lasth, r)
static inline int step(int lasth, int r, int h, int g) {
    if (lasth == 0) return 1;
    if (!(g <= lasth && lasth <= g + h)) return 0;
    if (g == 0 && h == lasth) { if (BLOCKFREE && r >= 2) return 0; return BLOCKFREE ? r + 1 : 1; }
    return 1;
}
int main(int argc, char **argv) {
    K = atoi(argv[1]); JMAX = atoi(argv[2]); int maxlen = argc > 3 ? atoi(argv[3]) : 14; size_t maxcfg = argc > 4 ? (size_t)atoll(argv[4]) : 20000000;
    if (argc > 5) BLOCKFREE = atoi(argv[5]);
    if (argc > 6) NOPACKET = atoi(argv[6]);
    Cfg start; start.push_back((char)0);
    int sid = get_id(start); cmask[sid] = 1;
    // ---- enumerate configurations with the classes in which they occur
    std::vector<int> queue; queue.push_back(sid);
    std::vector<unsigned char> expanded; std::vector<char> jdone;
    for (size_t head = 0; head < queue.size(); head++) {
        int x = queue[head];
        if (cfgs.size() > maxcfg) { printf("configuration limit\n"); return 1; }
        if (jdone.size() < cfgs.size()) { jdone.resize(cfgs.size(), 0); expanded.resize(cfgs.size(), 0); }
        if (!jdone[x]) {
            jdone[x] = 1;
            std::vector<Cfg> out; Cfg cx = cfgs[x]; moves(cx, out);
            std::vector<int> js;
            for (auto &d : out) js.push_back(get_id(d));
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
                if (nxt[(size_t)x * 6 + letter] == -2) { Cfg d; Cfg cx = cfgs[x]; int v = add_car(cx, h, g, d) ? get_id(d) : -1; nxt[(size_t)x * 6 + letter] = v; }
                int y = nxt[(size_t)x * 6 + letter];
                if (y < 0) continue;
                if (jdone.size() < cfgs.size()) { jdone.resize(cfgs.size(), 0); expanded.resize(cfgs.size(), 0); }
                unsigned char bit = (unsigned char)(1 << (1 + (h - 1) * 2 + (r2 - 1)));
                if ((cmask[y] | bit) != cmask[y]) { cmask[y] |= bit; queue.push_back(y); }
            }
        }
    }
    size_t nc = cfgs.size();
    size_t nedges = 0;
    for (size_t x = 0; x < nc; x++) { nedges += jsucc[x].size(); for (int y : jsucc[x]) jpred[y].push_back((int)x); }
    printf("K=%d JMAX=%d blockfree=%d: configurations %zu, move edges %zu\n", K, JMAX, BLOCKFREE, nc, nedges); fflush(stdout);
    std::vector<char> canfin(nc, 0);
    { std::vector<int> st; for (size_t x = 0; x < nc; x++) if (accepting(cfgs[x])) { canfin[x] = 1; st.push_back((int)x); }
      while (!st.empty()) { int x = st.back(); st.pop_back(); for (int y : jpred[x]) if (!canfin[y]) { canfin[y] = 1; st.push_back(y); } } }
    size_t ncf = 0; for (size_t x = 0; x < nc; x++) ncf += canfin[x];
    printf("configurations that can be finished by moves: %zu\n", ncf); fflush(stdout);
    // position classes: last letter ll (0..5), run r (1..2), parity -> index (ll * 2 + (r-1)) * 2 + par, 24 per configuration
    for (int e = 0; e < 6; e++) {
        int he = e / 3 + 1;
        std::vector<unsigned char> safe(nc * 24, 1);
        auto S = [&](size_t x, int ll, int r, int par) -> unsigned char & { return safe[x * 24 + (ll * 2 + (r - 1)) * 2 + par]; };
        for (size_t x = 0; x < nc; x++) for (int ll = 0; ll < 6; ll++) for (int r = 1; r <= 2; r++) {
            int bit = 1 << (1 + (ll / 3) * 2 + (r - 1));
            bool valid = (cmask[x] & bit) != 0 && !(r == 2 && ll % 3 != 0);
            if (!valid) { S(x, ll, r, 0) = 0; S(x, ll, r, 1) = 0; }
            else if (ll == e && !canfin[x]) S(x, ll, r, 0) = 0;
        }
        int iter = 0; bool changed = true;
        std::vector<char> B(nc);
        while (changed) {
            changed = false; iter++;
            std::vector<unsigned char> ok(nc * 24, 1);
            for (int par = 0; par < 2; par++) for (int h = 1; h <= 2; h++) for (int g = 0; g <= 2; g++) for (int r2 = 1; r2 <= 2; r2++) {
                if (r2 == 2 && g != 0) continue;
                int letter = (h - 1) * 3 + g; int npar = (par + h) & 1;
                std::vector<int> st;
                for (size_t x = 0; x < nc; x++) { int y = nxt[x * 6 + letter]; char a = (y >= 0 && S((size_t)y, letter, r2, npar)) ? 1 : 0; B[x] = a; if (a) st.push_back((int)x); }
                while (!st.empty()) { int x = st.back(); st.pop_back(); for (int y : jpred[x]) if (!B[y]) { B[y] = 1; st.push_back(y); } }
                for (int ll = 0; ll < 6; ll++) for (int r = 1; r <= 2; r++) {
                    if (step(ll / 3 + 1, r, h, g) != r2) continue;
                    for (size_t x = 0; x < nc; x++) if (!B[x]) ok[x * 24 + (ll * 2 + (r - 1)) * 2 + par] = 0;
                }
            }
            for (size_t i = 0; i < nc * 24; i++) if (safe[i] && !ok[i]) { safe[i] = 0; changed = true; }
        }
        size_t nsafe = 0; for (size_t i = 0; i < nc * 24; i++) nsafe += safe[i];
        printf("end letter %d;%d: fixed point after %d rounds, safe positions %zu\n", he, e % 3, iter, nsafe); fflush(stdout);
        if (nsafe == 0) continue;
        struct Node { std::vector<int> set; int ll, r, par; int parent, letter, len; };
        std::vector<Node> nodes; std::unordered_map<std::string, int> seen;
        auto keyof = [&](const std::vector<int> &v, int ll, int r, int par) { std::string k((const char *)v.data(), v.size() * sizeof(int)); k.push_back((char)ll); k.push_back((char)r); k.push_back((char)par); return k; };
        { Node r0; r0.set.push_back(sid); r0.ll = -1; r0.r = 0; r0.par = 0; r0.parent = -1; r0.letter = -1; r0.len = 0; nodes.push_back(r0); }
        std::vector<long long> badlen(maxlen + 2, 0), goodlen(maxlen + 2, 0);
        std::vector<int> mark(nc, -1); int stamp = 0; bool cyc = false; bool limit = false;
        for (size_t head = 0; head < nodes.size(); head++) {
            Node nd = nodes[head];
            if (nd.len >= maxlen) continue;
            if (nodes.size() > 400000) { limit = true; break; }
            std::vector<int> cl; stamp++;
            { std::vector<int> st = nd.set; for (int x : st) mark[x] = stamp;
              while (!st.empty()) { int x = st.back(); st.pop_back(); cl.push_back(x); for (int y : jsucc[x]) if (mark[y] != stamp) { mark[y] = stamp; st.push_back(y); } } }
            for (int h = 1; h <= 2; h++) for (int g = 0; g <= 2; g++) {
                int r2;
                if (nd.ll < 0) { if (!(g <= he && he <= g + h)) continue; r2 = 1; }     // first letter: compatible with the wall car e
                else { r2 = step(nd.ll / 3 + 1, nd.r, h, g); if (!r2) continue; }
                int letter = (h - 1) * 3 + g; int npar = (nd.par + h) & 1;
                std::vector<int> ns; bool good = false;
                for (int x : cl) { int y = nxt[(size_t)x * 6 + letter]; if (y < 0) continue; ns.push_back(y); if (S((size_t)y, letter, r2, npar)) good = true; }
                if (good) { goodlen[nd.len + 1]++; continue; }
                std::sort(ns.begin(), ns.end()); ns.erase(std::unique(ns.begin(), ns.end()), ns.end());
                std::string k = keyof(ns, letter, r2, npar);
                if (seen.count(k)) { cyc = true; continue; }
                Node c; c.set = ns; c.ll = letter; c.r = r2; c.par = npar; c.parent = (int)head; c.letter = letter; c.len = nd.len + 1;
                seen[k] = (int)nodes.size(); nodes.push_back(c); badlen[c.len]++;
            }
        }
        printf("   words without a good prefix (distinct states) by length:");
        for (int l = 1; l <= maxlen; l++) printf(" %lld", badlen[l]);
        printf("\n   repeated bad state: %s%s\n", cyc ? "yes" : "no", limit ? "  (node limit)" : "");
        int shown = 0;
        for (int x = (int)nodes.size() - 1; x > 0 && shown < 4; x--) {
            if (nodes[x].len < nodes.back().len) break;
            std::vector<int> w; for (int y = x; nodes[y].parent >= 0; y = nodes[y].parent) w.push_back(nodes[y].letter);
            printf("   bad word of length %d (read right to left):", nodes[x].len);
            for (int i = (int)w.size() - 1; i >= 0; i--) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3);
            printf("   set size %zu\n", nodes[x].set.size()); shown++;
        }
        fflush(stdout);
    }
    return 0;
}
