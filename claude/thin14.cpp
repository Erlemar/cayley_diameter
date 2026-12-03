// thin14 (built by mk_thin14.py from thin13.cpp): two closing sequences, A (lambda* after R_(q+1)) and
// B (lambda* after R_(q+2): late(0;1), lam(0;0), std(1;0), std(1;1)); a closing test passes when A or B can be finished.
// thin13 (built by mk_thin13.py from thin12.cpp): the closing test is computed on the fly, the table holds ordinary
// configurations only.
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
#include <omp.h>
typedef uint64_t u64;
static int CR = 4, CMAX = 30, WMAX = 11, TT = 4, BLOCKFREE = 1, MC = 3, ALPHA = 63;
// phase: 0 normal; k = 1..NCL: after closing letter k
struct Cfg { int n; unsigned char rk[16]; unsigned char ty[16]; int hp; int rl; int ph; };
struct Key { u64 a, b; bool operator==(const Key &o) const { return a == o.a && b == o.b; } };
struct KeyHash { size_t operator()(const Key &k) const { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; return (size_t)x; } };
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
static const int NSEQ = 2;
static const CL CLSEQ[NSEQ][NCL] = { { {1, 1, 1, 0}, {0, 0, 1, 0}, {2, 0, 0, 1}, {0, 1, 0, 0} }, { {1, 0, 1, 0}, {2, 0, 0, 1}, {0, 1, 0, 0}, {0, 1, 1, 0} } };
static const int FUTSEQ[NSEQ][NCL + 1] = { { 0, 12, 8, 3, 0 }, { 0, 11, 6, 3, 0 } };
static int CURSEQ = 0;
#pragma omp threadprivate(CURSEQ)
#define CLOSING (CLSEQ[CURSEQ])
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
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: thin12 CR CMAX WMAX [BLOCKFREE=1] [LOGSIZE=27] [maxF=60000000] [MC=3] [verbose=1]%c", 10); return 1; }
    CR = atoi(argv[1]); CMAX = atoi(argv[2]); WMAX = atoi(argv[3]); if (argc > 4) BLOCKFREE = atoi(argv[4]);
    int LOGSIZE = argc > 5 ? atoi(argv[5]) : 27; size_t maxF = argc > 6 ? (size_t)atoll(argv[6]) : 60000000;
    if (argc > 7) MC = atoi(argv[7]); int verbose = argc > 8 ? atoi(argv[8]) : 1;
    if (WMAX > 14) { fprintf(stderr, "window at most 14%c", 10); return 1; }
    if (getenv("THIN9_ALPHA")) ALPHA = atoi(getenv("THIN9_ALPHA"));
    int NOCLOSE = getenv("THIN12_NOCLOSE") ? atoi(getenv("THIN12_NOCLOSE")) : 0;
    int CAPC = std::min(15, WMAX + (getenv("THIN12_CAPX") ? atoi(getenv("THIN12_CAPX")) : 4));                 // window allowed during the closing letters
    size_t M = (size_t)1 << LOGSIZE; MASK = M - 1; KA.assign(M, 0); KB.assign(M, 0); ID.assign(M, NOID);
    // root: the block, and R_(q-1) with code 3 and no own left-mover
    Cfg b0; memset(&b0, 0, sizeof b0); b0.n = 3; b0.hp = 0; b0.rl = 31; b0.ph = 0; for (int i = 0; i < 3; i++) { b0.rk[i] = (unsigned char)i; b0.ty[i] = 1; }
    Cfg c0; if (add_any(b0, 0, 1, 0, 0, 0, WMAX, c0) != 0) { printf("cannot build the root%c", 10); return 2; }
    int C0 = 4 + CR;
    bool fresh; uint32_t start = insert(pack(c0), fresh);
    std::vector<u64> QA, QB; QA.push_back(pack(c0).a); QB.push_back(pack(c0).b);
    Cfg succ[48];
    for (size_t head = 0; head < QA.size(); head++) {
        Key k; k.a = QA[head]; k.b = QB[head]; Cfg c; unpack(k, c);
        if (droppable(c)) { Cfg d; do_drop(c, d); Key kd = pack(d); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } continue; }
        int cnt = move_succ(c, succ);
        for (int i = 0; i < cnt; i++) { Key kd = pack(succ[i]); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } }
        if (c.ph == 0) {
            for (int l = 0; l < 6; l++) { Cfg d; if (add_any(c, 0, l / 3 + 1, l % 3, 0, 1, WMAX, d) == 0) { Key kd = pack(d); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } } }
        }
        if (NCFG > M * 3 / 4) { printf("table too small (%zu configurations so far)%c", NCFG, 10); return 2; }
    }
    size_t N = QA.size();
    printf("thin12 CR=%d MC=%d CMAX=%d C0=%d WMAX=%d BLOCKFREE=%d ALPHA=%d NOCLOSE=%d: configurations %zu%c", CR, MC, CMAX, C0, WMAX, BLOCKFREE, ALPHA, NOCLOSE, N, 10); fflush(stdout);
    std::vector<uint32_t> mv_off(N + 1, 0), mv_dst; mv_dst.reserve(N * 3);
    std::vector<int32_t> dr(N, -1), let(N * 6, -1), nxt(N, -1); std::vector<uint16_t> wt(N); std::vector<unsigned char> stop(N, 0), hpof(N, 0), phof(N, 0), sorted(N, 0);
    size_t nclosing = 0;
    for (size_t i = 0; i < N; i++) {
        Key k; k.a = QA[i]; k.b = QB[i]; Cfg c; unpack(k, c);
        int inv = 0; for (int x = 0; x < c.n; x++) for (int y = x + 1; y < c.n; y++) if (c.rk[x] > c.rk[y]) inv++;
        wt[i] = (uint16_t)(c.n * 128 + inv); hpof[i] = (unsigned char)c.hp; phof[i] = (unsigned char)c.ph; sorted[i] = (inv == 0); if (c.ph) nclosing++;
        mv_off[i] = (uint32_t)mv_dst.size();
        if (droppable(c)) { Cfg d; do_drop(c, d); dr[i] = (int32_t)lookup(pack(d)); for (int l = 0; l < 6; l++) let[i * 6 + l] = -3; continue; }
        stop[i] = (c.ph == 0) ? 1 : 0;
        int cnt = move_succ(c, succ);
        for (int j = 0; j < cnt; j++) mv_dst.push_back(lookup(pack(succ[j])));
        if (c.ph == 0) {
            for (int l = 0; l < 6; l++) { Cfg d; int r = add_any(c, 0, l / 3 + 1, l % 3, 0, 1, WMAX, d); let[i * 6 + l] = r == 0 ? (int32_t)lookup(pack(d)) : r; }
        }
    }
    mv_off[N] = (uint32_t)mv_dst.size();
    printf("move edges %zu%c", mv_dst.size(), 10); fflush(stdout);
    { std::vector<u64>().swap(KA); std::vector<u64>().swap(KB); std::vector<uint32_t>().swap(ID); }
    int NT = omp_get_max_threads(); size_t BATCH = getenv("THIN10_BATCH") ? (size_t)atoll(getenv("THIN10_BATCH")) : 1024; int STOPEMPTY = getenv("THIN10_STOPEMPTY") ? atoi(getenv("THIN10_STOPEMPTY")) : 0;
    printf("threads %d, batch %zu%c", NT, BATCH, 10); fflush(stdout);
    struct Work { std::vector<signed char> val; std::vector<char> der; std::vector<uint32_t> touched; std::vector<std::vector<uint32_t> > bucket; std::vector<std::vector<Key> > cbucket; std::unordered_map<Key, int, KeyHash> cseen; std::vector<std::pair<uint32_t, signed char> > fullset, gens; };
    std::vector<Work> works(NT);
    for (int t = 0; t < NT; t++) { works[t].val.assign(N, -1); works[t].der.assign(N, 0); works[t].bucket.resize(18 * 128 + 2); works[t].cbucket.resize(160); }
    std::vector<uint32_t> g_id; std::vector<signed char> g_v; std::vector<size_t> f_off; std::vector<int32_t> parent; std::vector<signed char> pletter; std::vector<int32_t> depth; std::vector<unsigned char> ftag;
    std::vector<int32_t> anchor_head(N, -1), anchor_next;
    auto word_of = [&](int k) { std::string w; while (parent[k] >= 0) { char tmp[8]; snprintf(tmp, sizeof tmp, "%d;%d ", pletter[k] / 3 + 1, pletter[k] % 3); w = std::string(tmp) + w; k = parent[k]; } return w; };
    f_off.push_back(0); g_id.push_back(start); g_v.push_back((signed char)C0); f_off.push_back(1); parent.push_back(-1); pletter.push_back(-1); depth.push_back(0); ftag.push_back(0);
    anchor_next.push_back(anchor_head[start]); anchor_head[start] = 0;
    long long emptyAt = -1, firstclosefail = -1; size_t maxgens = 1, maxfull = 1, pruned = 0, tested = 0, dupes = 0, closetests = 0, closefail = 0, closesecond = 0; int mincredit = C0; int minslack = 1000;
    struct Cand { int32_t par; signed char letter; unsigned char tag; std::vector<std::pair<uint32_t, signed char> > gens; };
    size_t lastreport = 0;
    for (size_t head = 0; head + 1 < f_off.size(); ) {
        size_t nF = f_off.size() - 1;
        if (nF > maxF) { printf("stopped: more than %zu functions%c", maxF, 10); break; }
        if (STOPEMPTY && (emptyAt >= 0 || firstclosefail >= 0)) break;
        size_t hi = std::min(head + BATCH, nF);
        std::vector<std::vector<Cand> > out(hi - head); std::vector<int> empl(hi - head, -1); std::vector<int> cres(hi - head, 0);
        size_t s_pruned = 0, s_tested = 0, s_maxfull = 0, s_ctests = 0, s_cfail = 0, s_second = 0; int s_min = 1000, s_slack = 1000;
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:s_pruned,s_tested,s_ctests,s_cfail,s_second) reduction(max:s_maxfull) reduction(min:s_min,s_slack)
        for (long long hh = (long long)head; hh < (long long)hi; hh++) {
            Work &wk = works[omp_get_thread_num()]; std::vector<signed char> &val = wk.val; std::vector<char> &der = wk.der; std::vector<uint32_t> &touched = wk.touched; std::vector<std::vector<uint32_t> > &bucket = wk.bucket;
            auto touch = [&](uint32_t x, int &maxw) { touched.push_back(x); int w = wt[x]; bucket[w].push_back(x); if (w > maxw) maxw = w; };
            auto relax = [&](uint32_t y, int v, char from, int &dummy) { if (val[y] < 0) touch(y, dummy); if (v > val[y]) { val[y] = (signed char)v; der[y] = from; } else if (v == val[y] && from) der[y] = 1; };
            auto closure = [&](int maxw) {
                for (int w = maxw; w >= 0; w--) {
                    std::vector<uint32_t> &bk = bucket[w]; if (bk.empty()) continue;
                    for (size_t t2 = 0; t2 < bk.size(); t2++) { uint32_t c = bk[t2]; int v = val[c]; char from = (stop[c] || der[c]) ? 1 : 0; int dummy = 0;
                        if (dr[c] >= 0) relax((uint32_t)dr[c], v, from, dummy);
                        if (v >= MC) for (uint32_t e = mv_off[c]; e < mv_off[c + 1]; e++) relax(mv_dst[e], v - MC, from, dummy); }
                    bk.clear();
                }
            };
            int mytag = ftag[hh];
            // closing test on the generators: last letter (1;1), and the standard letters carry 2 left-movers mod 3
            if (!NOCLOSE && pletter[hh] == 1 && mytag == 2) {
                // best-first search over (configuration, closing phase).  key = 3 * moves - credit of the generator;
                // in phase ph (ph closing letters read) the key may not exceed CR * ph.  A sorted line after the last
                // closing letter is the goal.  States whose key plus three times the least number of moves still
                // needed exceeds CR * NCL are dropped.
                s_ctests++; int best = -1000; int usedseq = -1;
                for (int sq = 0; sq < NSEQ && best < 0; sq++) { CURSEQ = sq; const int *FUT = FUTSEQ[sq];
                const int OFF = 64; std::unordered_map<Key, int, KeyHash> &seen = wk.cseen; seen.clear();
                std::vector<std::vector<Key> > &cb = wk.cbucket; int lo = 1000, hi2 = -1000;
                auto consider = [&](const Cfg &d2, int key) {
                    int inv = 0; for (int x = 0; x < d2.n; x++) for (int y = x + 1; y < d2.n; y++) if (d2.rk[x] > d2.rk[y]) inv++;
                    int need = (inv + FUT[d2.ph] + 2) / 3;
                    if (key + 3 * need > CR * NCL) return;
                    if (key > CR * d2.ph) return;
                    Key kd = pack(d2); auto it = seen.find(kd);
                    if (it != seen.end() && it->second <= key) return;
                    seen[kd] = key; int bi = key + OFF; if (bi < 0) bi = 0; cb[bi].push_back(kd); if (bi < lo) lo = bi; if (bi > hi2) hi2 = bi; };
                for (size_t e = f_off[hh]; e < f_off[hh + 1]; e++) { Key k; k.a = QA[g_id[e]]; k.b = QB[g_id[e]]; Cfg c; unpack(k, c); Cfg d;
                    if (add_any(c, CLOSING[0].kind, CLOSING[0].h, CLOSING[0].g, CLOSING[0].ov, 0, CAPC, d) != 0) continue; d.ph = 1; consider(d, -(int)g_v[e]); }
                Cfg sc[48]; bool found = false; int foundkey = 0;
                for (int bi = (lo < 0 ? 0 : lo); bi <= CR * NCL + OFF && !found; bi++) {
                    if (bi >= (int)cb.size()) break;
                    std::vector<Key> &bk = cb[bi];
                    for (size_t t2 = 0; t2 < bk.size() && !found; t2++) { Key kk = bk[t2]; int key = bi - OFF; auto it = seen.find(kk); if (it == seen.end() || it->second != key) continue;
                        Cfg c; unpack(kk, c);
                        if (c.ph == NCL) { bool so = true; for (int x = 0; x + 1 < c.n; x++) if (c.rk[x] > c.rk[x + 1]) { so = false; break; } if (so) { found = true; foundkey = key; break; } }
                        if (droppable(c)) { Cfg d2; do_drop(c, d2); consider(d2, key); continue; }
                        int cnt = move_succ(c, sc); for (int j = 0; j < cnt; j++) consider(sc[j], key + MC);
                        if (c.ph < NCL) { const CL &cl = CLOSING[c.ph]; Cfg d; if (add_any(c, cl.kind, cl.h, cl.g, cl.ov, 0, CAPC, d) == 0) { d.ph = c.ph + 1; consider(d, key); } } }
                }
                for (int bi = 0; bi < (int)cb.size(); bi++) cb[bi].clear();
                if (found) { best = CR * NCL - foundkey; usedseq = sq; }
                }
                CURSEQ = 0; if (usedseq == 1) s_second++;
                if (best < 0) { s_cfail++; cres[hh - head] = 2; } else { cres[hh - head] = 1; if (best < s_slack) s_slack = best; }
            }
            touched.clear(); int maxw = -1;
            for (size_t e = f_off[hh]; e < f_off[hh + 1]; e++) { uint32_t x1 = g_id[e]; if (val[x1] < 0) touch(x1, maxw); if (g_v[e] > val[x1]) val[x1] = g_v[e]; }
            closure(maxw);
            wk.fullset.clear();
            for (uint32_t x : touched) { if (stop[x]) wk.fullset.push_back(std::make_pair(x, val[x])); val[x] = -1; der[x] = 0; }
            int hpall = hpof[g_id[f_off[hh]]]; int hp = hpall & 3, flag = hpall & 4;
            for (int l = 0; l < 6; l++) {
                int h = l / 3 + 1, g = l % 3;
                if (hp && !(g <= hp && hp <= g + h)) continue;
                if (BLOCKFREE && flag && g == 0 && hp == h) continue;
                if (!((ALPHA >> l) & 1)) continue;
                touched.clear(); maxw = -1;
                for (auto &e : wk.fullset) { int32_t c1 = let[(size_t)e.first * 6 + l]; if (c1 < 0) continue; int v = std::min((int)e.second + CR, CMAX);
                    if (val[c1] < 0) touch((uint32_t)c1, maxw); if (v > val[c1]) val[c1] = (signed char)v; }
                closure(maxw); s_tested++;
                if (touched.size() > s_maxfull) s_maxfull = touched.size();
                int best = -1; wk.gens.clear();
                for (uint32_t x : touched) if (stop[x]) { if (val[x] > best) best = val[x]; if (!der[x]) wk.gens.push_back(std::make_pair(x, val[x])); }
                if (best < 0) { for (uint32_t x : touched) { val[x] = -1; der[x] = 0; } if (empl[hh - head] < 0) empl[hh - head] = l; continue; }
                if (best < s_min) s_min = best;
                unsigned char ntag = (unsigned char)((mytag + g) % 3);
                bool dom = false;
                for (uint32_t x : touched) { if (!stop[x]) continue;
                    for (int32_t f = anchor_head[x]; f >= 0 && !dom; f = anchor_next[f]) { if (ftag[f] != ntag || pletter[f] != l) continue; bool ok = true;
                        for (size_t e = f_off[f]; e < f_off[f + 1]; e++) if (val[g_id[e]] < g_v[e]) { ok = false; break; }
                        if (ok) dom = true; }
                    if (dom) break; }
                for (uint32_t x : touched) { val[x] = -1; der[x] = 0; }
                if (dom) { s_pruned++; continue; }
                std::sort(wk.gens.begin(), wk.gens.end());
                Cand cd; cd.par = (int32_t)hh; cd.letter = (signed char)l; cd.tag = ntag; cd.gens = wk.gens; out[hh - head].push_back(cd);
            }
        }
        pruned += s_pruned; tested += s_tested; closetests += s_ctests; closefail += s_cfail; closesecond += s_second; if (s_maxfull > maxfull) maxfull = s_maxfull; if (s_min < mincredit) mincredit = s_min; if (s_slack < minslack) minslack = s_slack;
        for (size_t i = 0; i < hi - head; i++) {
            if (empl[i] >= 0 && emptyAt < 0) { emptyAt = (long long)(head + i); printf("EMPTY after the word: %s%d;%d%c", word_of((int)(head + i)).c_str(), empl[i] / 3 + 1, empl[i] % 3, 10); fflush(stdout); }
            if (cres[i] == 2 && firstclosefail < 0) { firstclosefail = (long long)(head + i); printf("CLOSING FAILS after the word: %s%c", word_of((int)(head + i)).c_str(), 10); fflush(stdout); }
        }
        std::unordered_multimap<unsigned long long, int> seen;
        for (size_t i = 0; i < hi - head; i++) for (Cand &cd : out[i]) {
            unsigned long long hsh = 1469598103934665603ULL + cd.tag * 7919 + (unsigned char)cd.letter * 104729; for (auto &e : cd.gens) { hsh ^= (unsigned long long)e.first * 131 + (unsigned char)e.second; hsh *= 1099511628211ULL; hsh ^= hsh >> 29; }
            bool dup = false; auto rg = seen.equal_range(hsh);
            for (auto it = rg.first; it != rg.second && !dup; ++it) { int f = it->second; size_t len = f_off[f + 1] - f_off[f]; if (len != cd.gens.size() || ftag[f] != cd.tag || pletter[f] != cd.letter) continue; bool same = true;
                for (size_t e = 0; e < len; e++) if (g_id[f_off[f] + e] != cd.gens[e].first || g_v[f_off[f] + e] != cd.gens[e].second) { same = false; break; }
                if (same) dup = true; }
            if (dup) { dupes++; continue; }
            if (cd.gens.size() > maxgens) maxgens = cd.gens.size();
            int bi = 0; for (size_t k = 1; k < cd.gens.size(); k++) if (cd.gens[k].second > cd.gens[bi].second) bi = (int)k;
            for (auto &e : cd.gens) { g_id.push_back(e.first); g_v.push_back(e.second); }
            int fid = (int)f_off.size() - 1; f_off.push_back(g_id.size()); parent.push_back(cd.par); pletter.push_back(cd.letter); depth.push_back(depth[cd.par] + 1); ftag.push_back(cd.tag);
            anchor_next.push_back(anchor_head[cd.gens[bi].first]); anchor_head[cd.gens[bi].first] = fid;
            seen.insert(std::make_pair(hsh, fid));
        }
        head = hi;
        if (verbose && head - lastreport >= 20000) { lastreport = head; printf("  explored %zu, kept %zu, pruned %zu, generators at most %zu (mean %.1f), closure at most %zu, least best credit %d, depth %d, closing tests %zu (only the second sequence works: %zu) failed %zu, least slack %d%c", head, f_off.size() - 1, pruned, maxgens, (double)g_id.size() / (f_off.size() - 1), maxfull, mincredit, depth[head - 1], closetests, closesecond, closefail, minslack, 10); fflush(stdout); }
    }
    size_t nF = f_off.size() - 1;
    printf("functions kept %zu, steps %zu, pruned %zu, duplicates %zu, generators at most %zu (mean %.1f), closure at most %zu, least best credit %d, largest depth %d%c", nF, tested, pruned, dupes, maxgens, (double)g_id.size() / nF, maxfull, mincredit, depth.back(), 10);
    printf("closing tests %zu, only the second sequence works %zu, failed %zu, least slack of a passed test %d%c", closetests, closesecond, closefail, minslack, 10);
    bool complete = (nF <= maxF) && !(STOPEMPTY && (emptyAt >= 0 || firstclosefail >= 0));
    if (emptyAt < 0 && closefail == 0 && complete) printf("RESULT: closed. Every word can be read (%d for each letter, %d for each move, cap %d, window %d) and every closing test holds%c", CR, MC, CMAX, WMAX, 10);
    else if (emptyAt >= 0) printf("RESULT: some word cannot be read%c", 10);
    else if (closefail > 0) printf("RESULT: some closing test fails%c", 10);
    else printf("RESULT: not closed within the limit%c", 10);
    return 0;
}
