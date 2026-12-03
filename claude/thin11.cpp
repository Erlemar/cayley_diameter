// thin11: the offline stream search of thin9/thin10 (antichain of credit functions, parallel batches), with
//   * a flag "a usable moment has occurred" on every configuration,
//   * closing tests for the hop seam of a ring.
//
// Stream model (as thin4/thin5/thin9): letters (h; g) read leftwards put a right-mover with code T - h and g
// left-movers at the left end; tokens carry target ranks; a move takes a token over the next three and lowers the
// number of inversions by 3 or 1; a token at the right end with the largest rank, not below the right-mover read
// last, is finished and leaves at once.  A letter brings CR units, a move costs MC, the credit is capped at CMAX.
//
// Usable moment (for laps of right jumps, Lemma 22 mirrored): no two left-movers of the window stand in the wrong
// order, and some right-mover has three left-movers immediately on its right.
//
// Hop seam: the ring is cut at a letter rho = (2;2).  rho jumps first over its two left-movers and the right-mover
// sigma on its right (which has h = 2).  The stream then starts with the two left-movers of rho (start state: SK = 2
// left-movers, last need 2) and credit C0 = 4 + CR - MC, reads the letters between, and at the end reads sigma as a
// letter of code 3 whose first own left-mover is rho ("closing letter", types g_sigma = 0, 1, 2).  After that the
// window must be sorted with credit >= 0, and a usable moment must have occurred before the closing letter.
// The closing test is made for every kept function and every closing letter that may follow it.
//
// usage: thin11 CR CMAX WMAX [T=4] [BLOCKFREE=1] [LOGSIZE=27] [C0=5] [maxF=60000000] [MC=3] [verbose=1]
// environment: THIN9_ALPHA (63), THIN9_SK (2), THIN9_HP (2), THIN11_CLOSE (1), THIN11_NOFLAG (0),
//              THIN10_BATCH (1024), THIN10_STOPEMPTY (0), THIN11_DUMP (file), OMP_NUM_THREADS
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
struct Cfg { int n; unsigned char rk[16]; unsigned char ty[16]; int hp; int rl; };     // hp = h | (flag << 2); h = 3: after the closing letter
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
static bool droppable(const Cfg &c) { return c.n > 0 && c.rk[c.n - 1] == c.n - 1 && c.rl != 31 && c.rk[c.n - 1] >= c.rl; }
static void do_drop(const Cfg &c, Cfg &d) { d = c; d.n = c.n - 1; if (c.rk[c.n - 1] == c.rl) d.rl = 31; }
// result: 0 ok, -1 not allowed after the last letter, -2 does not fit.  raw = 1: the closing letter (no rule is
// tested here, one more token is allowed, the result is marked with h = 3)
static int add_letter(const Cfg &c, int h, int g, Cfg &d, int raw) {
    int code = TT - h; int hp = c.hp & 3;
    if (hp == 3) return -1;
    if (!raw) {
        if (hp && !(g <= hp && hp <= g + h)) return -1;
        if (BLOCKFREE && (c.hp & 4) && g == 0 && hp == h) return -1;
        if (!((ALPHA >> ((h - 1) * 3 + g)) & 1)) return -1;
    }
    if (c.n + 1 + g > WMAX + (raw ? 1 : 0)) return -2;
    int keys[20], ty[20], m = 0; int lk[24], nl = 0;
    for (int i = 0; i < g; i++) lk[nl++] = -200 + 4 * i;
    { int ol[16], no = 0; for (int i = 0; i < c.n; i++) if (c.ty[i]) ol[no++] = 16 * c.rk[i] + 8; std::sort(ol, ol + no); for (int i = 0; i < no; i++) lk[nl++] = ol[i]; }
    if (code > nl) return -2;
    int rkey = code == 0 ? -300 : lk[code - 1] + 1;
    keys[m] = rkey; ty[m] = 0; m++;
    for (int i = 0; i < g; i++) { keys[m] = -200 + 4 * i; ty[m] = 1; m++; }
    for (int i = 0; i < c.n; i++) { keys[m] = 16 * c.rk[i] + 8; ty[m] = c.ty[i]; m++; }
    d.n = m;
    for (int i = 0; i < m; i++) { int r = 0; for (int j = 0; j < m; j++) if (keys[j] < keys[i]) r++; d.rk[i] = (unsigned char)r; d.ty[i] = (unsigned char)ty[i]; }
    d.rl = d.rk[0]; d.hp = raw ? 3 : (h | ((hp && g == 0 && hp == h) ? 4 : 0));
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
// may the closing letter sigma = (2; t) follow this configuration?
static bool closing_allowed(int hpall, int t) {
    int hp = hpall & 3; if (hp != 1 && hp != 2) return false;
    if (!(t <= hp && hp <= t + 2)) return false;
    if (BLOCKFREE && (hpall & 4) && t == 0 && hp == 2) return false;
    return true;
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: thin11 CR CMAX WMAX [T=4] [BLOCKFREE=1] [LOGSIZE=27] [C0=5] [maxF=60000000] [MC=3] [verbose=1]%c", 10); return 1; }
    CR = atoi(argv[1]); CMAX = atoi(argv[2]); WMAX = atoi(argv[3]); if (argc > 4) TT = atoi(argv[4]); if (argc > 5) BLOCKFREE = atoi(argv[5]);
    int LOGSIZE = argc > 6 ? atoi(argv[6]) : 27; int C0 = argc > 7 ? atoi(argv[7]) : 5; size_t maxF = argc > 8 ? (size_t)atoll(argv[8]) : 60000000;
    if (argc > 9) MC = atoi(argv[9]); int verbose = argc > 10 ? atoi(argv[10]) : 1;
    if (WMAX > 14) { fprintf(stderr, "window at most 14%c", 10); return 1; }
    if (getenv("THIN9_ALPHA")) ALPHA = atoi(getenv("THIN9_ALPHA"));
    int SK = getenv("THIN9_SK") ? atoi(getenv("THIN9_SK")) : 2, SHP = getenv("THIN9_HP") ? atoi(getenv("THIN9_HP")) : 2;
    int CLOSE = getenv("THIN11_CLOSE") ? atoi(getenv("THIN11_CLOSE")) : 1, NOFLAG = getenv("THIN11_NOFLAG") ? atoi(getenv("THIN11_NOFLAG")) : 0;
    size_t M = (size_t)1 << LOGSIZE; MASK = M - 1; KA.assign(M, 0); KB.assign(M, 0); ID.assign(M, NOID);
    Cfg c0; memset(&c0, 0, sizeof c0); c0.n = SK; c0.hp = SHP; c0.rl = 31; for (int i = 0; i < SK; i++) { c0.rk[i] = (unsigned char)i; c0.ty[i] = 1; }
    bool fresh; uint32_t start = insert(pack(c0), fresh);
    std::vector<u64> QA, QB; QA.push_back(pack(c0).a); QB.push_back(pack(c0).b);
    Cfg succ[48];
    for (size_t head = 0; head < QA.size(); head++) {
        Key k; k.a = QA[head]; k.b = QB[head]; Cfg c; unpack(k, c);
        if (droppable(c)) { Cfg d; do_drop(c, d); Key kd = pack(d); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } continue; }
        int cnt = move_succ(c, succ);
        for (int i = 0; i < cnt; i++) { Key kd = pack(succ[i]); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } }
        if ((c.hp & 3) != 3) {
            for (int l = 0; l < 6; l++) { Cfg d; if (add_letter(c, l / 3 + 1, l % 3, d, 0) == 0) { Key kd = pack(d); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } } }
            if (CLOSE) for (int t = 0; t < 3; t++) if (closing_allowed(c.hp, t)) { Cfg d; if (add_letter(c, 1, t + 1, d, 1) == 0) { Key kd = pack(d); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } } }
        }
        if (NCFG > M * 3 / 4) { printf("table too small (%zu configurations so far)%c", NCFG, 10); return 2; }
    }
    size_t N = QA.size();
    printf("thin11 T=%d CR=%d MC=%d CMAX=%d C0=%d WMAX=%d BLOCKFREE=%d ALPHA=%d start: %d left-movers, last need %d, CLOSE=%d NOFLAG=%d: configurations %zu%c", TT, CR, MC, CMAX, C0, WMAX, BLOCKFREE, ALPHA, SK, SHP, CLOSE, NOFLAG, N, 10); fflush(stdout);
    std::vector<uint32_t> mv_off(N + 1, 0), mv_dst; mv_dst.reserve(N * 3);
    std::vector<int32_t> dr(N, -1), let(N * 6, -1), clet(N * 3, -1); std::vector<uint16_t> wt(N); std::vector<unsigned char> stop(N, 0), hpof(N, 0), um(N, 0), sorted(N, 0);
    size_t nclosed = 0;
    for (size_t i = 0; i < N; i++) {
        Key k; k.a = QA[i]; k.b = QB[i]; Cfg c; unpack(k, c);
        int inv = 0; for (int x = 0; x < c.n; x++) for (int y = x + 1; y < c.n; y++) if (c.rk[x] > c.rk[y]) inv++;
        wt[i] = (uint16_t)(c.n * 128 + inv); hpof[i] = (unsigned char)c.hp; sorted[i] = (inv == 0);
        bool closed = (c.hp & 3) == 3; if (closed) nclosed++;
        if (!closed) {      // usable moment: left-movers in order, and a right-mover followed by three left-movers
            bool lord = true; int last = -1; for (int x = 0; x < c.n; x++) if (c.ty[x]) { if ((int)c.rk[x] < last) { lord = false; break; } last = c.rk[x]; }
            bool pk = false; for (int x = 0; x + 3 < c.n; x++) if (!c.ty[x] && c.ty[x + 1] && c.ty[x + 2] && c.ty[x + 3]) { pk = true; break; }
            um[i] = (lord && pk) ? 1 : 0;
        }
        mv_off[i] = (uint32_t)mv_dst.size();
        if (droppable(c)) { Cfg d; do_drop(c, d); dr[i] = (int32_t)lookup(pack(d)); for (int l = 0; l < 6; l++) let[i * 6 + l] = -3; continue; }
        stop[i] = closed ? 0 : 1;
        int cnt = move_succ(c, succ);
        for (int j = 0; j < cnt; j++) mv_dst.push_back(lookup(pack(succ[j])));
        if (!closed) {
            for (int l = 0; l < 6; l++) { Cfg d; int r = add_letter(c, l / 3 + 1, l % 3, d, 0); let[i * 6 + l] = r == 0 ? (int32_t)lookup(pack(d)) : r; }
            if (CLOSE) for (int t = 0; t < 3; t++) if (closing_allowed(c.hp, t)) { Cfg d; int r = add_letter(c, 1, t + 1, d, 1); clet[i * 3 + t] = r == 0 ? (int32_t)lookup(pack(d)) : -2; }
        }
    }
    mv_off[N] = (uint32_t)mv_dst.size();
    printf("move edges %zu, configurations after a closing letter %zu%c", mv_dst.size(), nclosed, 10); fflush(stdout);
    { std::vector<u64>().swap(KA); std::vector<u64>().swap(KB); std::vector<uint32_t>().swap(ID); std::vector<u64>().swap(QA); std::vector<u64>().swap(QB); }
    // closing values: least credit with which a configuration after the closing letter can be sorted
    const int INF = 255; std::vector<unsigned char> K1(N, 255);
    {
        std::vector<uint32_t> ord; ord.reserve(nclosed); for (size_t i = 0; i < N; i++) if ((hpof[i] & 3) == 3) ord.push_back((uint32_t)i);
        std::sort(ord.begin(), ord.end(), [&](uint32_t x, uint32_t y) { return wt[x] < wt[y]; });
        size_t fin = 0;
        for (uint32_t i : ord) {
            int best = INF;
            if (sorted[i]) best = 0;
            else if (dr[i] >= 0) best = K1[dr[i]];
            else for (uint32_t e = mv_off[i]; e < mv_off[i + 1]; e++) { int v = K1[mv_dst[e]]; if (v < INF && v + MC < best) best = v + MC; }
            if (best > CMAX) best = INF;
            K1[i] = (unsigned char)best; if (best < INF) fin++;
        }
        printf("closing configurations that can be sorted within the cap: %zu of %zu%c", fin, nclosed, 10); fflush(stdout);
    }
    int NT = omp_get_max_threads(); size_t BATCH = getenv("THIN10_BATCH") ? (size_t)atoll(getenv("THIN10_BATCH")) : 1024; int STOPEMPTY = getenv("THIN10_STOPEMPTY") ? atoi(getenv("THIN10_STOPEMPTY")) : 0;
    printf("threads %d, batch %zu%c", NT, BATCH, 10); fflush(stdout);
    // a function lives on pairs x = 2 * configuration + flag
    struct Work { std::vector<signed char> val; std::vector<char> der; std::vector<uint32_t> touched; std::vector<std::vector<uint32_t> > bucket; std::vector<std::pair<uint32_t, signed char> > fullset, gens; };
    std::vector<Work> works(NT);
    for (int t = 0; t < NT; t++) { works[t].val.assign(2 * N, -1); works[t].der.assign(2 * N, 0); works[t].bucket.resize(18 * 128 + 2); }
    std::vector<uint32_t> g_id; std::vector<signed char> g_v; std::vector<size_t> f_off; std::vector<int32_t> parent; std::vector<signed char> pletter; std::vector<int32_t> depth; std::vector<unsigned char> ftag;      // ftag = (left-movers of the letters read) mod 3
    std::vector<int32_t> anchor_head(2 * N, -1), anchor_next;
    int BRES = getenv("THIN11_BRES") ? atoi(getenv("THIN11_BRES")) : 1, G0 = getenv("THIN11_G0") ? atoi(getenv("THIN11_G0")) : 2;      // the ring must have b = BRES mod 3; G0 = left-movers of the letters not read (rho)
    int USETAG = getenv("THIN11_TAG") ? atoi(getenv("THIN11_TAG")) : 1;
    auto word_of = [&](int k) { std::string w; while (parent[k] >= 0) { char tmp[8]; snprintf(tmp, sizeof tmp, "%d;%d ", pletter[k] / 3 + 1, pletter[k] % 3); w = std::string(tmp) + w; k = parent[k]; } return w; };
    uint32_t start2 = 2 * start;
    f_off.push_back(0); g_id.push_back(start2); g_v.push_back((signed char)C0); f_off.push_back(1); parent.push_back(-1); pletter.push_back(-1); depth.push_back(0); ftag.push_back(0);
    anchor_next.push_back(anchor_head[start2]); anchor_head[start2] = 0;
    long long emptyAt = -1; size_t maxgens = 1, maxfull = 1, pruned = 0, tested = 0, dupes = 0, closefail = 0, closetests = 0, noflag_nodes = 0; int mincredit = C0; long long firstclosefail = -1; int firstclosetype = -1;
    struct Cand { int32_t par; signed char letter; unsigned char tag; std::vector<std::pair<uint32_t, signed char> > gens; };
    size_t lastreport = 0;
    long long ctab[7][3], ftab[7][3]; memset(ctab, 0, sizeof ctab); memset(ftab, 0, sizeof ftab);
    for (size_t head = 0; head + 1 < f_off.size(); ) {
        size_t nF = f_off.size() - 1;
        if (nF > maxF) { printf("stopped: more than %zu functions%c", maxF, 10); break; }
        if (STOPEMPTY && (emptyAt >= 0 || firstclosefail >= 0)) break;
        size_t hi = std::min(head + BATCH, nF);
        std::vector<std::vector<Cand> > out(hi - head); std::vector<int> empl(hi - head, -1), cfail(hi - head, -1);
        std::vector<unsigned char> cres((hi - head) * 3, 0);      // 1 tested and passed, 2 tested and failed
        size_t s_pruned = 0, s_tested = 0, s_maxfull = 0, s_ctests = 0, s_cfail = 0, s_noflag = 0; int s_min = 1000;
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:s_pruned,s_tested,s_ctests,s_cfail,s_noflag) reduction(max:s_maxfull) reduction(min:s_min)
        for (long long hh = (long long)head; hh < (long long)hi; hh++) {
            Work &wk = works[omp_get_thread_num()]; std::vector<signed char> &val = wk.val; std::vector<char> &der = wk.der; std::vector<uint32_t> &touched = wk.touched; std::vector<std::vector<uint32_t> > &bucket = wk.bucket;
            auto touch = [&](uint32_t x, int &maxw) { touched.push_back(x); int w = wt[x >> 1]; bucket[w].push_back(x); if (w > maxw) maxw = w; };
            auto relax = [&](uint32_t y, int v, char from, int &dummy) { if (val[y] < 0) touch(y, dummy); if (v > val[y]) { val[y] = (signed char)v; der[y] = from; } else if (v == val[y] && from) der[y] = 1; };
            auto closure = [&](int maxw) {
                for (int w = maxw; w >= 0; w--) {
                    std::vector<uint32_t> &bk = bucket[w]; if (bk.empty()) continue;
                    for (size_t t2 = 0; t2 < bk.size(); t2++) { uint32_t x = bk[t2]; uint32_t c = x >> 1; uint32_t u = x & 1; int v = val[x]; char from = (stop[c] || der[x]) ? 1 : 0; int dummy = 0;
                        if (!u && um[c]) relax(x | 1, v, from, dummy);
                        if (dr[c] >= 0) relax(2 * (uint32_t)dr[c] + u, v, from, dummy);
                        if (v >= MC) for (uint32_t e = mv_off[c]; e < mv_off[c + 1]; e++) relax(2 * mv_dst[e] + u, v - MC, from, dummy); }
                    bk.clear();
                }
            };
            touched.clear(); int maxw = -1;
            for (size_t e = f_off[hh]; e < f_off[hh + 1]; e++) { uint32_t x1 = g_id[e]; if (val[x1] < 0) touch(x1, maxw); if (g_v[e] > val[x1]) val[x1] = g_v[e]; }
            closure(maxw);
            wk.fullset.clear(); bool anyflag = false;
            for (uint32_t x : touched) { if (stop[x >> 1]) { wk.fullset.push_back(std::make_pair(x, val[x])); if (x & 1) anyflag = true; } val[x] = -1; der[x] = 0; }
            if (!anyflag) s_noflag++;
            int hpall = hpof[g_id[f_off[hh]] >> 1]; int hp = hpall & 3, flag = hpall & 4;
            // closing tests
            int mytag = ftag[hh];
            if (CLOSE) for (int t = 0; t < 3; t++) if (closing_allowed(hpall, t) && (!USETAG || (G0 + mytag + t) % 3 == BRES)) {
                s_ctests++; bool ok = false;
                for (auto &e : wk.fullset) { if (!NOFLAG && !(e.first & 1)) continue; int32_t c1 = clet[(size_t)(e.first >> 1) * 3 + t]; if (c1 < 0) continue; int k1 = K1[c1]; if (k1 < INF && std::min((int)e.second + CR, CMAX) >= k1) { ok = true; break; } }
                cres[(hh - head) * 3 + t] = ok ? 1 : 2;
                if (!ok) { s_cfail++; if (cfail[hh - head] < 0) cfail[hh - head] = t; }
            }
            for (int l = 0; l < 6; l++) {
                int h = l / 3 + 1, g = l % 3;
                if (hp && !(g <= hp && hp <= g + h)) continue;
                if (BLOCKFREE && flag && g == 0 && hp == h) continue;
                if (!((ALPHA >> l) & 1)) continue;
                touched.clear(); maxw = -1;
                for (auto &e : wk.fullset) { int32_t c1 = let[(size_t)(e.first >> 1) * 6 + l]; if (c1 < 0) continue; int v = std::min((int)e.second + CR, CMAX); uint32_t y = 2 * (uint32_t)c1 + (e.first & 1);
                    if (val[y] < 0) touch(y, maxw); if (v > val[y]) val[y] = (signed char)v; }
                closure(maxw); s_tested++;
                if (touched.size() > s_maxfull) s_maxfull = touched.size();
                int best = -1; wk.gens.clear();
                for (uint32_t x : touched) if (stop[x >> 1]) { if (val[x] > best) best = val[x]; if (!der[x]) wk.gens.push_back(std::make_pair(x, val[x])); }
                if (best < 0) { for (uint32_t x : touched) { val[x] = -1; der[x] = 0; } if (empl[hh - head] < 0) empl[hh - head] = l; continue; }
                if (best < s_min) s_min = best;
                bool dom = false;
                for (uint32_t x : touched) { if (!stop[x >> 1]) continue;
                    for (int32_t f = anchor_head[x]; f >= 0 && !dom; f = anchor_next[f]) { if (USETAG && ftag[f] != (unsigned char)((mytag + g) % 3)) continue; bool ok = true;
                        for (size_t e = f_off[f]; e < f_off[f + 1]; e++) if (val[g_id[e]] < g_v[e]) { ok = false; break; }
                        if (ok) dom = true; }
                    if (dom) break; }
                for (uint32_t x : touched) { val[x] = -1; der[x] = 0; }
                if (dom) { s_pruned++; continue; }
                std::sort(wk.gens.begin(), wk.gens.end());
                Cand cd; cd.par = (int32_t)hh; cd.letter = (signed char)l; cd.tag = (unsigned char)((mytag + g) % 3); cd.gens = wk.gens; out[hh - head].push_back(cd);
            }
        }
        pruned += s_pruned; tested += s_tested; closetests += s_ctests; closefail += s_cfail; noflag_nodes += s_noflag; if (s_maxfull > maxfull) maxfull = s_maxfull; if (s_min < mincredit) mincredit = s_min;
        for (size_t i = 0; i < hi - head; i++) for (int t = 0; t < 3; t++) if (cres[i * 3 + t]) { int ll = pletter[head + i] < 0 ? 6 : pletter[head + i]; ctab[ll][t]++; if (cres[i * 3 + t] == 2) ftab[ll][t]++; }
        for (size_t i = 0; i < hi - head; i++) {
            if (empl[i] >= 0 && emptyAt < 0) { emptyAt = (long long)(head + i); printf("EMPTY after the word: %s%d;%d%c", word_of((int)(head + i)).c_str(), empl[i] / 3 + 1, empl[i] % 3, 10); fflush(stdout); }
            if (cfail[i] >= 0 && firstclosefail < 0) { firstclosefail = (long long)(head + i); firstclosetype = cfail[i]; printf("CLOSING FAILS after the word: %s then sigma = 2;%d%c", word_of((int)(head + i)).c_str(), cfail[i], 10); fflush(stdout); }
        }
        std::unordered_multimap<unsigned long long, int> seen;
        for (size_t i = 0; i < hi - head; i++) for (Cand &cd : out[i]) {
            unsigned long long hsh = 1469598103934665603ULL; for (auto &e : cd.gens) { hsh ^= (unsigned long long)e.first * 131 + (unsigned char)e.second; hsh *= 1099511628211ULL; hsh ^= hsh >> 29; }
            bool dup = false; auto rg = seen.equal_range(hsh);
            for (auto it = rg.first; it != rg.second && !dup; ++it) { int f = it->second; size_t len = f_off[f + 1] - f_off[f]; if (len != cd.gens.size()) continue; if (USETAG && ftag[f] != cd.tag) continue; bool same = true;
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
        if (verbose && head - lastreport >= 20000) { lastreport = head; printf("  explored %zu, kept %zu, pruned %zu, generators at most %zu (mean %.1f), closure at most %zu, least best credit %d, depth %d, closing tests %zu failed %zu, nodes without a usable moment %zu%c", head, f_off.size() - 1, pruned, maxgens, (double)g_id.size() / (f_off.size() - 1), maxfull, mincredit, depth[head - 1], closetests, closefail, noflag_nodes, 10); fflush(stdout); }
    }
    size_t nF = f_off.size() - 1;
    printf("functions kept %zu, steps %zu, pruned %zu, duplicates %zu, generators at most %zu (mean %.1f), closure at most %zu, least best credit %d, largest depth %d%c", nF, tested, pruned, dupes, maxgens, (double)g_id.size() / nF, maxfull, mincredit, depth.back(), 10);
    printf("closing tests %zu, failed %zu; nodes whose function has no configuration with a usable moment: %zu%c", closetests, closefail, noflag_nodes, 10);
    for (int ll = 0; ll < 7; ll++) { bool any = false; for (int t = 0; t < 3; t++) if (ctab[ll][t]) any = true; if (!any) continue;
        if (ll < 6) printf("   last letter %d;%d:", ll / 3 + 1, ll % 3); else printf("   no letter read:");
        for (int t = 0; t < 3; t++) if (ctab[ll][t]) printf("  sigma=2;%d failed %lld of %lld", t, ftab[ll][t], ctab[ll][t]); printf("%c", 10); }
    bool complete = (nF <= maxF) && !(STOPEMPTY && (emptyAt >= 0 || firstclosefail >= 0));
    if (emptyAt < 0 && closefail == 0 && complete) printf("RESULT: closed. Every word can be read (%d units for each letter, %d for each move, start credit %d, cap %d, window %d), and every closing test holds%c", CR, MC, C0, CMAX, WMAX, 10);
    else if (emptyAt >= 0) printf("RESULT: some word cannot be read%c", 10);
    else if (closefail > 0) printf("RESULT: every word can be read so far, but some closing test fails%c", 10);
    else printf("RESULT: not closed within the limit%c", 10);
    if (getenv("THIN11_DUMP") && emptyAt < 0 && closefail == 0 && complete) {
        FILE *fo = fopen(getenv("THIN11_DUMP"), "wb"); unsigned long long hdr[4] = { (unsigned long long)nF, (unsigned long long)g_id.size(), (unsigned long long)N, 11 }; fwrite(hdr, 8, 4, fo);
        fwrite(f_off.data(), sizeof(size_t), f_off.size(), fo); fwrite(g_id.data(), 4, g_id.size(), fo); fwrite(g_v.data(), 1, g_v.size(), fo); fclose(fo);
        printf("certificate written%c", 10);
    }
    return 0;
}
