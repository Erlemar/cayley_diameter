// thin12: offline stream search for the LINE of the retyped lap route (Lemma 23), flat context.
//
// The line (section 23 of TILING_MODEL.md): a tight ring with b = 1 mod 3 that has six letters (1;1) in a row,
// R_(q-1) .. R_(q+4) in position order.  rho* = R_q becomes left-typed, lambda* = the left-mover after R_(q+1)
// becomes right-typed, p = (b - 4)/3 laps of right jumps come first.  The remainder is a line that starts at the
// block (three left-typed tokens) and is read leftwards:
//     R_(q-1) with no own left-mover (code 3)              -- inside the root
//     the letters R_(q-2), R_(q-3), ..., R_(q+5), R_(q+4) of the ring as they are (R_(q+4) = (1;1))
//     closing letters:  late(1;1)   R_(q+3): its own left-mover ends on the right of the lowest left-mover present
//                       std (0;1)   R_(q+2): code 4
//                       lam (0;0)   lambda*: code 4, ends on the right of the right-mover read before it
//                       std (1;0)   R_(q+1): code 3
// (checked against the remainder computed from the ring by line_model.py).  The budget of the remainder is
// floor((4a + 4)/3) moves for a = number of right-typed tokens = number of letters: 4 units to start with, 4 for
// every letter, 3 for every move, never below 0, and the line must end sorted.
//
// The search: antichain of credit functions over all words (as thin10.cpp), every node tagged with the number of
// left-movers read mod 3.  Closing test at every node whose last letter is (1;1) and whose tag fits b = 1 mod 3:
// some generator (c, v) must have v >= K0(c), K0 = least credit with which the closing letters can be read from c
// and the line sorted (moves before the first closing letter included, so generators are enough).
//
// usage: thin12 CR CMAX WMAX [BLOCKFREE=1] [LOGSIZE=27] [maxF=60000000] [MC=3] [verbose=1]
// environment: THIN9_ALPHA (63), THIN10_BATCH (1024), THIN10_STOPEMPTY (0), THIN12_NOCLOSE (0), OMP_NUM_THREADS
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
typedef uint64_t u64;
static int CR = 4, CMAX = 30, WMAX = 11, TT = 4, BLOCKFREE = 1, MC = 3, ALPHA = 63;
// phase: 0 normal; k = 1..NCL: after closing letter k
struct Cfg { int n; unsigned char rk[16]; unsigned char ty[16]; int hp; int rl; int ph; };
struct Key { u64 a, b; };
static inline Key pack(const Cfg &c) {
    Key k; k.a = (u64)c.n; k.b = (u64)c.hp | ((u64)c.rl << 3) | ((u64)c.ph << 60);
    for (int i = 0; i < c.n; i++) { u64 t = (u64)(c.rk[i] | (c.ty[i] << 4));
        if (i < 12) k.a |= t << (4 + 5 * i); else k.b |= t << (8 + 5 * (i - 12)); }
    return k;
}
static inline void unpack(const Key &k, Cfg &c) {
    c.n = (int)(k.a & 15); c.hp = (int)(k.b & 7); c.rl = (int)((k.b >> 3) & 31); c.ph = (int)((k.b >> 60) & 7);
    for (int i = 0; i < c.n; i++) { u64 t = (i < 12) ? (k.a >> (4 + 5 * i)) & 31 : (k.b >> (8 + 5 * (i - 12))) & 31; c.rk[i] = (unsigned char)(t & 15); c.ty[i] = (unsigned char)(t >> 4); }
}
static u64 MASK; static std::vector<u64> KA, KB; static std::vector<uint32_t> ID; static size_t NCFG = 0;
static const uint32_t NOID = 0xFFFFFFFFu;
static inline u64 hashk(const Key &k) { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 32; return x; }
static inline uint32_t lookup(const Key &k) {
    u64 s = hashk(k) & MASK;
    while (ID[s] != NOID) { if (KA[s] == k.a && KB[s] == k.b) return ID[s]; s = (s + 1) & MASK; }
    return NOID;
}
static inline uint32_t insert(const Key &k, bool &fresh) {
    u64 s = hashk(k) & MASK;
    while (ID[s] != NOID) { if (KA[s] == k.a && KB[s] == k.b) { fresh = false; return ID[s]; } s = (s + 1) & MASK; }
    ID[s] = (uint32_t)NCFG; KA[s] = k.a; KB[s] = k.b; fresh = true; NCFG++; return ID[s];
}
// closing letters: kind 0 std, 1 late, 2 lam
struct CL { int kind, h, g, ov; };
static const int NCL = 4;
static const CL CLOSING[NCL] = { {1, 1, 1, 0}, {0, 0, 1, 0}, {2, 0, 0, 1}, {0, 1, 0, 0} };
// in the phase before a lam letter the right-mover read last must stay (lambda* still has to pass it)
static inline bool strict_phase(int ph) { return ph >= 1 && ph < NCL && CLOSING[ph].kind == 2; }
static bool droppable(const Cfg &c) {
    if (!(c.n > 0 && c.rk[c.n - 1] == c.n - 1 && c.rl != 31)) return false;
    if (strict_phase(c.ph)) return c.rk[c.n - 1] > c.rl;
    return c.rk[c.n - 1] >= c.rl;
}
static void do_drop(const Cfg &c, Cfg &d) { d = c; d.n = c.n - 1; if (c.rk[c.n - 1] == c.rl) d.rl = 31; }
// general letter: kind 0 std, 1 late, 2 lam.  rule = 1: the rules of tight words are tested (ordinary letters).
// result: 0 ok, -1 not allowed, -2 does not fit
static int add_any(const Cfg &c, int kind, int h, int g, int ov, int rule, int cap, Cfg &d) {
    int code = TT - h; int hp = c.hp & 3;
    if (rule) {
        if (hp && !(g <= hp && hp <= g + h)) return -1;
        if (BLOCKFREE && (c.hp & 4) && g == 0 && hp == h) return -1;
        if (!((ALPHA >> ((h - 1) * 3 + g)) & 1)) return -1;
    }
    if (c.n + 1 + g > cap || c.n + 1 + g > 15) return -2;      // at most 15 tokens can be packed
    int keys[20], ty[20], m = 0; int lk[24], nl = 0; int own[4];
    int ol[16], no = 0; for (int i = 0; i < c.n; i++) if (c.ty[i]) ol[no++] = 16 * c.rk[i] + 8; std::sort(ol, ol + no);
    if (kind == 1) { if (no == 0) return -2; for (int i = 0; i < g; i++) own[i] = ol[0] + 1 + i; }
    else for (int i = 0; i < g; i++) own[i] = -200 + 4 * i;
    for (int i = 0; i < g; i++) lk[nl++] = own[i];
    for (int i = 0; i < no; i++) lk[nl++] = ol[i];
    std::sort(lk, lk + nl);
    if (code > nl) return -2;
    int rkey = code == 0 ? -300 : lk[code - 1] + (kind == 1 ? 3 : 1);
    if (kind == 2) {
        int rs[16], nr = 0; for (int i = 0; i < c.n; i++) if (!c.ty[i] && 16 * c.rk[i] + 8 > rkey) rs[nr++] = 16 * c.rk[i] + 8; std::sort(rs, rs + nr);
        if (nr < ov) return -2;
        rkey = rs[ov - 1] + 1;
    }
    keys[m] = rkey; ty[m] = 0; m++;
    for (int i = 0; i < g; i++) { keys[m] = own[i]; ty[m] = 1; m++; }
    for (int i = 0; i < c.n; i++) { keys[m] = 16 * c.rk[i] + 8; ty[m] = c.ty[i]; m++; }
    d.n = m;
    for (int i = 0; i < m; i++) { int r = 0; for (int j = 0; j < m; j++) if (keys[j] < keys[i]) r++; d.rk[i] = (unsigned char)r; d.ty[i] = (unsigned char)ty[i]; }
    for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) if (d.rk[i] == d.rk[j]) return -2;      // equal keys: should not happen
    d.rl = d.rk[0]; d.hp = (h == 0 ? 3 : h) | ((rule && hp && g == 0 && hp == h) ? 4 : 0); d.ph = c.ph;
    return 0;
}
static int move_succ(const Cfg &c, Cfg *out) {
    int cnt = 0;
    for (int p = 0; p + 3 < c.n; p++) {
        { int dl = 0; for (int i = 1; i <= 3; i++) dl += (c.rk[p + i] < c.rk[p]) ? -1 : 1;
          if (dl == -3 || dl == -1) { Cfg &d = out[cnt++]; d = c; unsigned char r0 = c.rk[p], t0 = c.ty[p]; for (int i = 0; i < 3; i++) { d.rk[p + i] = c.rk[p + i + 1]; d.ty[p + i] = c.ty[p + i + 1]; } d.rk[p + 3] = r0; d.ty[p + 3] = t0; } }
        { int dl = 0; for (int i = 0; i <= 2; i++) dl += (c.rk[p + i] > c.rk[p + 3]) ? -1 : 1;
          if (dl == -3 || dl == -1) { Cfg &d = out[cnt++]; d = c; unsigned char r3 = c.rk[p + 3], t3 = c.ty[p + 3]; for (int i = 3; i >= 1; i--) { d.rk[p + i] = c.rk[p + i - 1]; d.ty[p + i] = c.ty[p + i - 1]; } d.rk[p] = r3; d.ty[p] = t3; } }
    }
    return cnt;
}
struct KeyHash2 { size_t operator()(const Key &k) const { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; return (size_t)x; } };
struct KeyEq2 { bool operator()(const Key &x, const Key &y) const { return x.a == y.a && x.b == y.b; } };
// linewin: least number of moves for one line of the retyped route, read as a stream with a bounded window.
// usage: linewin WMIN WMAX word      word = digits of the standard letters (h-1)*3+g read after R_(q-1); the root and the
// four closing letters of the flat context are added.  For each window: least number of moves, or "none".
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: linewin WMIN WMAX word%c", 10); return 1; }
    int W0 = atoi(argv[1]), W1 = atoi(argv[2]); std::vector<int> word; for (const char *p = argv[3]; *p; p++) word.push_back(*p - '0');
    int nlet = 1 + (int)word.size() + NCL; int budget = (4 * nlet + 4) / 3;
    printf("letters %d, budget floor((4a+4)/3) = %d%c", nlet, budget, 10);
    for (WMAX = W0; WMAX <= W1; WMAX++) {
        int CAPC = std::min(15, WMAX + 4);      // at most 15 tokens can be packed
        typedef std::unordered_map<Key, int, KeyHash2, KeyEq2> Map;
        Map cur;
        Cfg b0; memset(&b0, 0, sizeof b0); b0.n = 3; b0.hp = 0; b0.rl = 31; b0.ph = 0; for (int i = 0; i < 3; i++) { b0.rk[i] = (unsigned char)i; b0.ty[i] = 1; }
        Cfg c0; add_any(b0, 0, 1, 0, 0, 0, WMAX, c0); cur[pack(c0)] = 0;
        int total = (int)word.size() + NCL; bool dead = false; size_t maxstates = 0;
        for (int step = 0; step <= total && !dead; step++) {
            // closure under moves (cost 1) and forced drops, by layers of cost
            int maxm = budget + 2;
            std::vector<std::vector<Key> > layer(maxm + 2);
            for (auto &kv : cur) if (kv.second <= maxm) layer[kv.second].push_back(kv.first);
            Cfg sc[48];
            for (int m = 0; m <= maxm; m++) for (size_t t = 0; t < layer[m].size(); t++) { Key kk = layer[m][t]; auto it = cur.find(kk); if (it == cur.end() || it->second != m) continue;
                Cfg c; unpack(kk, c);
                auto push = [&](const Cfg &d, int mm) { if (mm > maxm) return; Key kd = pack(d); auto it2 = cur.find(kd); if (it2 == cur.end() || it2->second > mm) { cur[kd] = mm; layer[mm].push_back(kd); } };
                if (droppable(c)) { Cfg d; do_drop(c, d); push(d, m); continue; }
                int cnt = move_succ(c, sc); for (int j = 0; j < cnt; j++) push(sc[j], m + 1); }
            if (cur.size() > maxstates) maxstates = cur.size();
            if (step == total) break;
            Map nx;
            for (auto &kv : cur) { Cfg c; unpack(kv.first, c); if (droppable(c)) continue; Cfg d; int r;
                if (step < (int)word.size()) r = add_any(c, 0, word[step] / 3 + 1, word[step] % 3, 0, 0, WMAX, d);
                else { const CL &cl = CLOSING[step - (int)word.size()]; r = add_any(c, cl.kind, cl.h, cl.g, cl.ov, 0, CAPC, d); if (r == 0) d.ph = step - (int)word.size() + 1; }
                if (r != 0) continue; Key kd = pack(d); auto it2 = nx.find(kd); if (it2 == nx.end() || it2->second > kv.second) nx[kd] = kv.second; }
            cur.swap(nx); if (cur.empty()) dead = true;
        }
        int best = -1;
        if (!dead) for (auto &kv : cur) { Cfg c; unpack(kv.first, c); bool so = true; for (int x = 0; x + 1 < c.n; x++) if (c.rk[x] > c.rk[x + 1]) { so = false; break; } if (so && (best < 0 || kv.second < best)) best = kv.second; }
        if (best >= 0) printf("window %d: least number of moves %d (%s), states at most %zu%c", WMAX, best, best <= budget ? "within the budget" : "over", maxstates, 10);
        else printf("window %d: none within %d moves, states at most %zu%c", WMAX, budget + 2, maxstates, 10);
        fflush(stdout);
    }
    return 0;
}
