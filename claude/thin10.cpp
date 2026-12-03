// thin10 (parallel batches, built by mk_thin10.py from thin9.cpp)
// environment: THIN10_BATCH (1024), THIN10_STOPEMPTY (0), THIN10_DUMP (file for the kept functions), OMP_NUM_THREADS
// thin9: antichain subset construction with credit on the stream model of thin5.cpp, with a compact table.
//
// Model (as thin4.cpp / thin5.cpp): letters (h; g) read leftwards put a right-mover with code T - h and g
// left-movers at the left end; tokens carry target ranks; a move takes a token over the next three and lowers the
// number of inversions by 3 or 1; a token at the right end with the largest rank, not below the right-mover read
// last, is finished and leaves at once.  A letter brings CR units of credit, a move costs MC, the credit is capped
// at CMAX.
//
// Offline question: can EVERY word be read (the player knows the whole word)?  After a prefix u the state is the
// function F_u(configuration) = largest credit the player can have there.  F is stored by its generators.  A new
// function G is not explored if some kept function F lies below it.  The search ends when no new function
// appears; then every word can be read if no function was empty.
//
// usage: thin9 CR CMAX WMAX [T=4] [LAM=0] [BLOCKFREE=1] [LOGSIZE=27] [C0=CMAX] [maxF=4000000] [MC=3] [verbose=1]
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
static int CR = 4, CMAX = 12, WMAX = 11, TT = 4, LAM = 0, BLOCKFREE = 1, MC = 3;
static int ALPHA = 63;      // bit l set: letter l = (h-1)*3+g is in the alphabet (environment THIN9_ALPHA)
struct Cfg { int n; unsigned char rk[16]; unsigned char ty[16]; int hp; int rl; };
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
// result: 0 ok, -1 not allowed after the last letter, -2 does not fit
static int add_letter(const Cfg &c, int h, int g, Cfg &d) {
    int code = TT - h; int hp = c.hp & 3;
    if (hp && !(g <= hp && hp <= g + h)) return -1;
    if (BLOCKFREE && (c.hp & 4) && g == 0 && hp == h) return -1;
    if (!((ALPHA >> ((h - 1) * 3 + g)) & 1)) return -1;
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
    if (argc < 4) { fprintf(stderr, "usage: thin9 CR CMAX WMAX [T=4] [LAM=0] [BLOCKFREE=1] [LOGSIZE=27] [C0=CMAX] [maxF=4000000] [MC=3] [verbose=1]%c", 10); return 1; }
    CR = atoi(argv[1]); CMAX = atoi(argv[2]); WMAX = atoi(argv[3]); if (argc > 4) TT = atoi(argv[4]); if (argc > 5) LAM = atoi(argv[5]); if (argc > 6) BLOCKFREE = atoi(argv[6]);
    int LOGSIZE = argc > 7 ? atoi(argv[7]) : 27; int C0 = argc > 8 ? atoi(argv[8]) : CMAX; size_t maxF = argc > 9 ? (size_t)atoll(argv[9]) : 4000000;
    if (argc > 10) MC = atoi(argv[10]); int verbose = argc > 11 ? atoi(argv[11]) : 1;
    if (WMAX > 14) { fprintf(stderr, "window at most 14%c", 10); return 1; }
    size_t M = (size_t)1 << LOGSIZE; MASK = M - 1; KA.assign(M, 0); KB.assign(M, 0); ID.assign(M, NOID);
    if (getenv("THIN9_ALPHA")) ALPHA = atoi(getenv("THIN9_ALPHA"));
    int SK = getenv("THIN9_SK") ? atoi(getenv("THIN9_SK")) : 3, SHP = getenv("THIN9_HP") ? atoi(getenv("THIN9_HP")) : 0;      // start: SK finished left-movers, last need SHP (0 = none)
    Cfg c0; memset(&c0, 0, sizeof c0); c0.n = SK; c0.hp = SHP; c0.rl = 31; for (int i = 0; i < SK; i++) { c0.rk[i] = (unsigned char)i; c0.ty[i] = 1; }
    bool fresh; uint32_t start = insert(pack(c0), fresh);
    // breadth first search; the keys of the configurations in the order of their ids
    std::vector<u64> QA, QB; QA.push_back(pack(c0).a); QB.push_back(pack(c0).b);
    Cfg succ[40];
    for (size_t head = 0; head < QA.size(); head++) {
        Key k; k.a = QA[head]; k.b = QB[head]; Cfg c; unpack(k, c);
        if (droppable(c)) { Cfg d; do_drop(c, d); Key kd = pack(d); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } continue; }
        int cnt = move_succ(c, succ);
        for (int i = 0; i < cnt; i++) { Key kd = pack(succ[i]); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } }
        for (int l = 0; l < 6; l++) { Cfg d; if (add_letter(c, l / 3 + 1, l % 3, d) == 0) { Key kd = pack(d); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } } }
        if (NCFG > M * 3 / 4) { printf("table too small (%zu configurations so far)%c", NCFG, 10); return 2; }
    }
    size_t N = QA.size();
    printf("T=%d CR=%d MC=%d CMAX=%d C0=%d WMAX=%d LAM=%d BLOCKFREE=%d ALPHA=%d start: %d left-movers, last need %d: configurations %zu%c", TT, CR, MC, CMAX, C0, WMAX, LAM, BLOCKFREE, ALPHA, SK, SHP, N, 10); fflush(stdout);
    // successor arrays
    std::vector<uint32_t> mv_off(N + 1, 0), mv_dst; mv_dst.reserve(N * 3);
    std::vector<int32_t> dr(N, -1), let(N * 6, -1); std::vector<uint16_t> wt(N); std::vector<unsigned char> stop(N, 0), hpof(N, 0);
    for (size_t i = 0; i < N; i++) {
        Key k; k.a = QA[i]; k.b = QB[i]; Cfg c; unpack(k, c);
        int inv = 0; for (int x = 0; x < c.n; x++) for (int y = x + 1; y < c.n; y++) if (c.rk[x] > c.rk[y]) inv++;
        wt[i] = (uint16_t)(c.n * 128 + inv); hpof[i] = (unsigned char)c.hp;
        mv_off[i] = (uint32_t)mv_dst.size();
        if (droppable(c)) { Cfg d; do_drop(c, d); dr[i] = (int32_t)lookup(pack(d)); for (int l = 0; l < 6; l++) let[i * 6 + l] = -3; continue; }
        stop[i] = 1;
        int cnt = move_succ(c, succ);
        for (int j = 0; j < cnt; j++) mv_dst.push_back(lookup(pack(succ[j])));
        for (int l = 0; l < 6; l++) { Cfg d; int r = add_letter(c, l / 3 + 1, l % 3, d); let[i * 6 + l] = r == 0 ? (int32_t)lookup(pack(d)) : r; }
    }
    mv_off[N] = (uint32_t)mv_dst.size();
    printf("move edges %zu%c", mv_dst.size(), 10); fflush(stdout);
    { std::vector<u64>().swap(KA); std::vector<u64>().swap(KB); std::vector<uint32_t>().swap(ID); std::vector<u64>().swap(QA); std::vector<u64>().swap(QB); }
    // the antichain construction, in parallel batches (thin10)
    int NT = omp_get_max_threads(); size_t BATCH = getenv("THIN10_BATCH") ? (size_t)atoll(getenv("THIN10_BATCH")) : 1024; int STOPEMPTY = getenv("THIN10_STOPEMPTY") ? atoi(getenv("THIN10_STOPEMPTY")) : 0;
    printf("threads %d, batch %zu%c", NT, BATCH, 10); fflush(stdout);
    struct Work { std::vector<signed char> val; std::vector<char> der; std::vector<uint32_t> touched; std::vector<std::vector<uint32_t> > bucket; std::vector<std::pair<uint32_t, signed char> > fullset, gens; };
    std::vector<Work> works(NT);
    for (int t = 0; t < NT; t++) { works[t].val.assign(N, -1); works[t].der.assign(N, 0); works[t].bucket.resize(17 * 128 + 2); }
    // functions: generators in flat arrays
    std::vector<uint32_t> g_id; std::vector<signed char> g_v; std::vector<size_t> f_off; std::vector<int32_t> parent; std::vector<signed char> pletter; std::vector<int32_t> depth;
    std::vector<int32_t> anchor_head(N, -1), anchor_next;
    auto word_of = [&](int k) { std::string w; while (parent[k] >= 0) { char tmp[8]; snprintf(tmp, sizeof tmp, "%d;%d ", pletter[k] / 3 + 1, pletter[k] % 3); w = std::string(tmp) + w; k = parent[k]; } return w; };
    f_off.push_back(0); g_id.push_back(start); g_v.push_back((signed char)C0); f_off.push_back(1); parent.push_back(-1); pletter.push_back(-1); depth.push_back(0);
    anchor_next.push_back(anchor_head[start]); anchor_head[start] = 0;
    long long emptyAt = -1; size_t maxgens = 1, maxfull = 1, pruned = 0, tested = 0, dupes = 0; int mincredit = C0;
    struct Cand { int32_t par; signed char letter; std::vector<std::pair<uint32_t, signed char> > gens; };
    size_t lastreport = 0;
    for (size_t head = 0; head + 1 < f_off.size(); ) {
        size_t nF = f_off.size() - 1;
        if (nF > maxF) { printf("stopped: more than %zu functions%c", maxF, 10); break; }
        if (STOPEMPTY && emptyAt >= 0) break;
        size_t hi = std::min(head + BATCH, nF);
        std::vector<std::vector<Cand> > out(hi - head); std::vector<long long> emp(hi - head, -1); std::vector<int> empl(hi - head, -1);
        size_t s_pruned = 0, s_tested = 0, s_maxfull = 0; int s_min = 1000;
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:s_pruned,s_tested) reduction(max:s_maxfull) reduction(min:s_min)
        for (long long hh = (long long)head; hh < (long long)hi; hh++) {
            Work &wk = works[omp_get_thread_num()]; std::vector<signed char> &val = wk.val; std::vector<char> &der = wk.der; std::vector<uint32_t> &touched = wk.touched; std::vector<std::vector<uint32_t> > &bucket = wk.bucket;
            auto touch = [&](uint32_t c, int &maxw) { touched.push_back(c); bucket[wt[c]].push_back(c); if ((int)wt[c] > maxw) maxw = wt[c]; };
            auto closure = [&](int maxw) {
                for (int w = maxw; w >= 0; w--) {
                    std::vector<uint32_t> &bk = bucket[w]; if (bk.empty()) continue;
                    for (size_t t2 = 0; t2 < bk.size(); t2++) { uint32_t c = bk[t2]; int v = val[c]; char from = (stop[c] || der[c]) ? 1 : 0; int dummy = 0;
                        if (dr[c] >= 0) { uint32_t sx = (uint32_t)dr[c]; if (val[sx] < 0) touch(sx, dummy);
                            if (v > val[sx]) { val[sx] = (signed char)v; der[sx] = from; } else if (v == val[sx] && from) der[sx] = 1; }
                        if (v >= MC) for (uint32_t e = mv_off[c]; e < mv_off[c + 1]; e++) { uint32_t sx = mv_dst[e]; if (val[sx] < 0) touch(sx, dummy);
                            if (v - MC > val[sx]) { val[sx] = (signed char)(v - MC); der[sx] = from; } else if (v - MC == val[sx] && from) der[sx] = 1; } }
                    bk.clear();
                }
            };
            touched.clear(); int maxw = -1;
            for (size_t e = f_off[hh]; e < f_off[hh + 1]; e++) { uint32_t c1 = g_id[e]; if (val[c1] < 0) touch(c1, maxw); if (g_v[e] > val[c1]) val[c1] = g_v[e]; }
            closure(maxw);
            wk.fullset.clear(); for (uint32_t c : touched) { if (stop[c]) wk.fullset.push_back(std::make_pair(c, val[c])); val[c] = -1; der[c] = 0; }
            int hpall = hpof[g_id[f_off[hh]]]; int hp = hpall & 3, flag = hpall & 4;
            for (int l = 0; l < 6; l++) {
                int h = l / 3 + 1, g = l % 3;
                if (hp && !(g <= hp && hp <= g + h)) continue;
                if (BLOCKFREE && flag && g == 0 && hp == h) continue;
                if (!((ALPHA >> l) & 1)) continue;
                touched.clear(); maxw = -1; int cr = CR + LAM * (1 - g);
                for (auto &e : wk.fullset) { int32_t c1 = let[(size_t)e.first * 6 + l]; if (c1 < 0) continue; int v = std::min((int)e.second + cr, CMAX);
                    if (val[c1] < 0) touch((uint32_t)c1, maxw); if (v > val[c1]) val[c1] = (signed char)v; }
                closure(maxw); s_tested++;
                if (touched.size() > s_maxfull) s_maxfull = touched.size();
                int best = -1; wk.gens.clear();
                for (uint32_t c : touched) if (stop[c]) { if (val[c] > best) best = val[c]; if (!der[c]) wk.gens.push_back(std::make_pair(c, val[c])); }
                if (best < 0) { for (uint32_t c : touched) { val[c] = -1; der[c] = 0; } if (emp[hh - head] < 0) { emp[hh - head] = hh; empl[hh - head] = l; } continue; }
                if (best < s_min) s_min = best;
                bool dom = false;
                for (uint32_t c : touched) { if (!stop[c]) continue;
                    for (int32_t f = anchor_head[c]; f >= 0 && !dom; f = anchor_next[f]) { bool ok = true;
                        for (size_t e = f_off[f]; e < f_off[f + 1]; e++) if (val[g_id[e]] < g_v[e]) { ok = false; break; }
                        if (ok) dom = true; }
                    if (dom) break; }
                for (uint32_t c : touched) { val[c] = -1; der[c] = 0; }
                if (dom) { s_pruned++; continue; }
                std::sort(wk.gens.begin(), wk.gens.end());
                Cand cd; cd.par = (int32_t)hh; cd.letter = (signed char)l; cd.gens = wk.gens; out[hh - head].push_back(cd);
            }
        }
        pruned += s_pruned; tested += s_tested; if (s_maxfull > maxfull) maxfull = s_maxfull; if (s_min < mincredit) mincredit = s_min;
        for (size_t i = 0; i < hi - head; i++) if (emp[i] >= 0 && emptyAt < 0) { emptyAt = emp[i]; printf("EMPTY after the word: %s%d;%d%c", word_of((int)emp[i]).c_str(), empl[i] / 3 + 1, empl[i] % 3, 10); fflush(stdout); }
        // sequential merge; exact duplicates inside the batch are dropped
        size_t batch_first = f_off.size() - 1;
        std::unordered_multimap<unsigned long long, int> seen;
        for (size_t i = 0; i < hi - head; i++) for (Cand &cd : out[i]) {
            unsigned long long hsh = 1469598103934665603ULL; for (auto &e : cd.gens) { hsh ^= (unsigned long long)e.first * 131 + (unsigned char)e.second; hsh *= 1099511628211ULL; hsh ^= hsh >> 29; }
            bool dup = false; auto rg = seen.equal_range(hsh);
            for (auto it = rg.first; it != rg.second && !dup; ++it) { int f = it->second; size_t len = f_off[f + 1] - f_off[f]; if (len != cd.gens.size()) continue; bool same = true;
                for (size_t e = 0; e < len; e++) if (g_id[f_off[f] + e] != cd.gens[e].first || g_v[f_off[f] + e] != cd.gens[e].second) { same = false; break; }
                if (same) dup = true; }
            if (dup) { dupes++; continue; }
            if (cd.gens.size() > maxgens) maxgens = cd.gens.size();
            int bi = 0; for (size_t k = 1; k < cd.gens.size(); k++) if (cd.gens[k].second > cd.gens[bi].second) bi = (int)k;
            for (auto &e : cd.gens) { g_id.push_back(e.first); g_v.push_back(e.second); }
            int fid = (int)f_off.size() - 1; f_off.push_back(g_id.size()); parent.push_back(cd.par); pletter.push_back(cd.letter); depth.push_back(depth[cd.par] + 1);
            anchor_next.push_back(anchor_head[cd.gens[bi].first]); anchor_head[cd.gens[bi].first] = fid;
            seen.insert(std::make_pair(hsh, fid));
        }
        (void)batch_first;
        head = hi;
        if (verbose && head - lastreport >= 20000) { lastreport = head; printf("  explored %zu, kept %zu, pruned %zu, duplicates %zu, generators at most %zu (mean %.1f), closure at most %zu, least best credit %d, depth %d%c", head, f_off.size() - 1, pruned, dupes, maxgens, (double)g_id.size() / (f_off.size() - 1), maxfull, mincredit, depth[head - 1], 10); fflush(stdout); }
    }
    size_t nF = f_off.size() - 1;
    printf("functions kept %zu, steps %zu, pruned %zu, duplicates %zu, generators at most %zu (mean %.1f), closure at most %zu, least best credit %d, largest depth %d%c", nF, tested, pruned, dupes, maxgens, (double)g_id.size() / nF, maxfull, mincredit, depth.back(), 10);
    if (emptyAt < 0 && nF <= maxF) printf("RESULT: closed. Every word can be read with %d units for each letter and %d for each move (start credit %d, cap %d, window %d)%c", CR, MC, C0, CMAX, WMAX, 10);
    else if (emptyAt >= 0) printf("RESULT: some word cannot be read%c", 10);
    else printf("RESULT: not closed within the limit%c", 10);
    if (getenv("THIN10_DUMP") && emptyAt < 0 && nF <= maxF) {
        // certificate: the kept functions (generators as packed keys are not kept here; ids refer to the breadth first order of the table)
        FILE *fo = fopen(getenv("THIN10_DUMP"), "wb"); unsigned long long hdr[4] = { (unsigned long long)nF, (unsigned long long)g_id.size(), (unsigned long long)N, 0 }; fwrite(hdr, 8, 4, fo);
        fwrite(f_off.data(), sizeof(size_t), f_off.size(), fo); fwrite(g_id.data(), 4, g_id.size(), fo); fwrite(g_v.data(), 1, g_v.size(), fo); fclose(fo);
        printf("certificate written%c", 10);
    }
    return 0;
}
