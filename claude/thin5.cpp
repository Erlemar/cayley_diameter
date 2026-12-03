// Compact version of thin4.cpp (leftward stream game for one lap of right jumps with bumps), for larger windows.
// A configuration is packed into two machine words, kept in one open-addressing table; the successors are
// recomputed in every sweep of the value iteration, so nothing but the keys and two value bytes is stored.
//
// Model (as thin4.cpp): letters (h; g) read leftwards put a right-mover with code T - h and g left-movers at the
// left end; tokens carry target ranks; a move takes a token over the next three and lowers the number of
// inversions by 3 or 1; a token at the right end with the largest rank, not below the right-mover read last, is
// finished and leaves at once.  A letter with gap g brings CR + LAM (1 - g) units of credit, a move costs 3, the
// credit is capped at CMAX.  Value = least credit from which the player survives for ever.
//
// usage: thin5 CR CMAX WMAX [T=4] [LAM=0] [BLOCKFREE=1] [LOGSIZE=27]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <algorithm>
typedef uint64_t u64;
static int CR = 4, CMAX = 12, WMAX = 11, TT = 4, LAM = 0, BLOCKFREE = 1;
struct Cfg { int n; unsigned char rk[16]; unsigned char ty[16]; int hp; int rl; };     // hp = h | (flag << 2); rl = rank of the last right-mover, 31 = gone
struct Key { u64 a, b; };
static inline Key pack(const Cfg &c) {
    Key k; k.a = (u64)c.n; k.b = (u64)c.hp | ((u64)c.rl << 3);
    for (int i = 0; i < c.n; i++) { u64 t = (u64)(c.rk[i] | (c.ty[i] << 4));
        if (i < 12) k.a |= t << (4 + 5 * i); else k.b |= t << (8 + 5 * (i - 12)); }
    return k;
}
static inline void unpack(const Key &k, Cfg &c) {
    c.n = (int)(k.a & 15); c.hp = (int)(k.b & 7); c.rl = (int)((k.b >> 3) & 31);
    for (int i = 0; i < c.n; i++) { u64 t = (i < 12) ? (k.a >> (4 + 5 * i)) & 31 : (k.b >> (8 + 5 * (i - 12))) & 31; c.rk[i] = (unsigned char)(t & 15); c.ty[i] = (unsigned char)(t >> 4); }
}
static u64 MASK; static std::vector<u64> KA, KB; static std::vector<unsigned char> used, VA, VP; static size_t NCFG = 0;
static inline u64 hashk(const Key &k) { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 32; return x; }
static inline long long lookup(const Key &k) {       // slot or -1
    u64 s = hashk(k) & MASK;
    while (used[s]) { if (KA[s] == k.a && KB[s] == k.b) return (long long)s; s = (s + 1) & MASK; }
    return -1;
}
static inline u64 insert(const Key &k, bool &fresh) {
    u64 s = hashk(k) & MASK;
    while (used[s]) { if (KA[s] == k.a && KB[s] == k.b) { fresh = false; return s; } s = (s + 1) & MASK; }
    used[s] = 1; KA[s] = k.a; KB[s] = k.b; fresh = true; NCFG++; return s;
}
static bool droppable(const Cfg &c) { return c.n > 0 && c.rk[c.n - 1] == c.n - 1 && c.rl != 31 && c.rk[c.n - 1] >= c.rl; }
static void do_drop(const Cfg &c, Cfg &d) { d = c; d.n = c.n - 1; if (c.rk[c.n - 1] == c.rl) d.rl = 31; }
// result: 0 ok, -1 not allowed after the last letter, -2 does not fit
static int add_letter(const Cfg &c, int h, int g, Cfg &d) {
    int code = TT - h; int hp = c.hp & 3;
    if (hp && !(g <= hp && hp <= g + h)) return -1;
    if (BLOCKFREE && (c.hp & 4) && g == 0 && hp == h) return -1;
    if (c.n + 1 + g > WMAX) return -2;
    int keys[16], ty[16], m = 0; int lk[20], nl = 0;
    for (int i = 0; i < g; i++) lk[nl++] = -200 + 4 * i;
    { int ol[16], no = 0; for (int i = 0; i < c.n; i++) if (c.ty[i]) ol[no++] = 16 * c.rk[i] + 8; std::sort(ol, ol + no); for (int i = 0; i < no; i++) lk[nl++] = ol[i]; }
    if (code > nl) return -2;
    int rkey = code == 0 ? -300 : lk[code - 1] + 1;
    keys[m] = rkey; ty[m] = 0; m++;
    for (int i = 0; i < g; i++) { keys[m] = -200 + 4 * i; ty[m] = 1; m++; }
    for (int i = 0; i < c.n; i++) { keys[m] = 16 * c.rk[i] + 8; ty[m] = c.ty[i]; m++; }
    d.n = m;
    for (int i = 0; i < m; i++) { int r = 0; for (int j = 0; j < m; j++) if (keys[j] < keys[i]) r++; d.rk[i] = (unsigned char)r; d.ty[i] = (unsigned char)ty[i]; }
    d.rl = d.rk[0]; d.hp = h | ((hp && g == 0 && hp == h) ? 4 : 0);
    return 0;
}
// successors by moves; returns the number written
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
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: thin5 CR CMAX WMAX [T=4] [LAM=0] [BLOCKFREE=1] [LOGSIZE=27]\n"); return 1; }
    CR = atoi(argv[1]); CMAX = atoi(argv[2]); WMAX = atoi(argv[3]); if (argc > 4) TT = atoi(argv[4]); if (argc > 5) LAM = atoi(argv[5]); if (argc > 6) BLOCKFREE = atoi(argv[6]);
    int LOGSIZE = argc > 7 ? atoi(argv[7]) : 27;
    if (WMAX > 14) { fprintf(stderr, "window at most 14\n"); return 1; }
    size_t M = (size_t)1 << LOGSIZE; MASK = M - 1; KA.assign(M, 0); KB.assign(M, 0); used.assign(M, 0);
    Cfg c0; memset(&c0, 0, sizeof c0); c0.n = 3; c0.hp = 0; c0.rl = 31; for (int i = 0; i < 3; i++) { c0.rk[i] = (unsigned char)i; c0.ty[i] = 1; }
    bool fresh; u64 start = insert(pack(c0), fresh);
    std::vector<uint32_t> queue; queue.push_back((uint32_t)start);
    Cfg succ[40];
    for (size_t head = 0; head < queue.size(); head++) {
        Key k; k.a = KA[queue[head]]; k.b = KB[queue[head]]; Cfg c; unpack(k, c);
        if (droppable(c)) { Cfg d; do_drop(c, d); u64 s = insert(pack(d), fresh); if (fresh) queue.push_back((uint32_t)s); continue; }
        int cnt = move_succ(c, succ);
        for (int i = 0; i < cnt; i++) { u64 s = insert(pack(succ[i]), fresh); if (fresh) queue.push_back((uint32_t)s); }
        for (int l = 0; l < 6; l++) { Cfg d; if (add_letter(c, l / 3 + 1, l % 3, d) == 0) { u64 s = insert(pack(d), fresh); if (fresh) queue.push_back((uint32_t)s); } }
        if (NCFG > M * 3 / 4) { printf("table too small (%zu configurations so far)\n", NCFG); return 2; }
    }
    size_t N = queue.size();
    printf("T=%d CR=%d CMAX=%d WMAX=%d LAM=%d BLOCKFREE=%d: configurations %zu\n", TT, CR, CMAX, WMAX, LAM, BLOCKFREE, N); fflush(stdout);
    VA.assign(M, 0); VP.assign(M, 0);
    // order for the player phase: fewer tokens first, then fewer inversions
    { std::vector<uint32_t> wt(N); std::vector<uint32_t> cntw(16 * 128 + 2, 0);
      for (size_t i = 0; i < N; i++) { Key k; k.a = KA[queue[i]]; k.b = KB[queue[i]]; Cfg c; unpack(k, c); int inv = 0; for (int x = 0; x < c.n; x++) for (int y = x + 1; y < c.n; y++) if (c.rk[x] > c.rk[y]) inv++; wt[i] = (uint32_t)(c.n * 128 + std::min(inv, 127)); cntw[wt[i] + 1]++; }
      for (size_t w = 1; w < cntw.size(); w++) cntw[w] += cntw[w - 1];
      std::vector<uint32_t> ord(N); for (size_t i = 0; i < N; i++) ord[cntw[wt[i]]++] = queue[i];
      queue.swap(ord); }
    const int INF = 255;
    for (int iter = 1; iter <= 100000; iter++) {
        bool ch = false;
        for (size_t i = 0; i < N; i++) {
            u64 s = queue[i]; Key k; k.a = KA[s]; k.b = KB[s]; Cfg c; unpack(k, c);
            int worst = 0;
            if (droppable(c)) worst = INF;                 // not a place to stop
            else for (int l = 0; l < 6; l++) { Cfg d; int r = add_letter(c, l / 3 + 1, l % 3, d); if (r == -1) continue; int need;
                if (r == -2) need = INF; else { long long t = lookup(pack(d)); int v = VP[t]; int cr = CR + LAM * (1 - l % 3); need = v > CMAX ? INF : std::max(0, v - cr); }
                if (need > worst) worst = need; }
            if (worst != VA[s]) { VA[s] = (unsigned char)worst; ch = true; }
        }
        for (size_t i = 0; i < N; i++) {
            u64 s = queue[i]; Key k; k.a = KA[s]; k.b = KB[s]; Cfg c; unpack(k, c);
            int best = VA[s];
            if (droppable(c)) { Cfg d; do_drop(c, d); long long t = lookup(pack(d)); best = VP[t]; }
            else { int cnt = move_succ(c, succ);
                for (int j = 0; j < cnt; j++) { long long t = lookup(pack(succ[j])); int v = VP[t]; int need = v >= INF - 3 ? INF : v + 3; if (need > CMAX) need = INF; if (need < best) best = need; } }
            if (best != VP[s]) { VP[s] = (unsigned char)best; ch = true; }
        }
        size_t fin = 0; for (size_t i = 0; i < N; i++) if (VA[queue[i]] < INF) fin++;
        printf("  iteration %d: start value %d, configurations with a finite value %zu\n", iter, (int)VA[start], fin); fflush(stdout);
        if (!ch) { printf("converged after %d iterations\n", iter); break; }
        if (fin == 0) { printf("no configuration with a finite value is left\n"); break; }
    }
    if (VA[start] >= INF) printf("RESULT: no strategy from the start\n");
    else printf("RESULT: the player can go on for ever from the start with credit %d (%d units for each letter, 3 for each move)\n", (int)VA[start], CR);
    return 0;
}
