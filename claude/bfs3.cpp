// Exhaustive BFS of Cay(S_n, wrapped consecutive 4-cycles, both directions), 2 bits per state,
// with on-the-fly statistics for the "admissible set" analysis.
//
//   states: 0 unvisited, 1 next, 2 current, 3 done   (packed 32 per 64-bit word, index = Lehmer rank)
//   hist[b][e][d]: number of x at distance d with b in the admissible offset interval of x
//                  and e = (n-b)*b - L(x) bumps  (L = cyclic adjacent-transposition length)
//   examples:      up to EXN example ranks per (b,e,d) cell
//   layer dumps:   all ranks of layers with at most DUMP_MAX states (written as u64 binary)
//   violators:     x with 3d - ab > delta(ab) for some admissible b with min(a,b) >= 4
//
// Usage: bfs3 N out_prefix [threads] [ckpt_dir] [ckpt_min_seconds] [resume(0/1)]
// Output text is ASCII only.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <omp.h>
#ifdef __linux__
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
#endif
typedef unsigned long long u64;
static int N;
static u64 FACT[21];
static inline void unrank(u64 r, int *arr) {
    u64 avail = 0xFEDCBA9876543210ULL;
    for (int i = 0; i < N; i++) {
        u64 f = FACT[N - 1 - i];
        int d = (int)(r / f); r -= (u64)d * f;
        arr[i] = (int)((avail >> (4 * d)) & 15);
        u64 low = (d == 0) ? 0 : ((1ULL << (4 * d)) - 1);
        avail = (avail & low) | ((avail >> 4) & ~low);
    }
}
static inline u64 rankp(const int *arr) {
    u64 r = 0; unsigned used = 0;
    for (int i = 0; i < N; i++) {
        int v = arr[i];
        int c = v - __builtin_popcount(used & ((1u << v) - 1));
        r += (u64)c * FACT[N - 1 - i];
        used |= 1u << v;
    }
    return r;
}
#define MB 17
#define ME 72
#define MD 40
#define EXN 8
static const u64 DUMP_MAX = 30000000ULL;
static const u64 M1 = 0x5555555555555555ULL;
static double now_s() {
    static auto t0 = std::chrono::steady_clock::now();
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
static inline int delta_of(int m) { static const int dl[3] = {3, 2, 4}; return dl[m % 3]; }

static std::atomic<u64> *st;
static u64 total, nwords;
static u64 hist[MB][ME][MD];
static u64 exs[MB][ME][MD][EXN];
static unsigned char exn[MB][ME][MD];
static std::vector<u64> layer_counts;
static std::vector<double> layer_secs;
static u64 viol_count = 0;
static std::vector<u64> viol_examples;

static void write_results(const std::string &prefix, int depth, u64 visited, bool final_) {
    std::string path = prefix + (final_ ? "_hist.txt" : "_hist_partial.txt");
    FILE *o = fopen(path.c_str(), "w");
    if (!o) return;
    fprintf(o, "# n=%d %s depth_done=%d visited=%llu total=%llu complete=%d\n# layers:", N,
            final_ ? "FINAL" : "PARTIAL", depth, visited, total, (int)(visited == total));
    for (u64 c : layer_counts) fprintf(o, " %llu", c);
    fprintf(o, "\n# layer_secs:");
    for (double s : layer_secs) fprintf(o, " %.0f", s);
    fprintf(o, "\n# F_violators(min(a,b)>=4, 3d-ab>delta): %llu\n", viol_count);
    for (int b = 0; b <= N; b++) for (int e2 = 0; e2 < ME; e2++) for (int d2 = 0; d2 < MD; d2++)
        if (hist[b][e2][d2]) {
            fprintf(o, "%d %d %d %llu", b, e2, d2, hist[b][e2][d2]);
            for (int t = 0; t < exn[b][e2][d2]; t++) fprintf(o, " %llu", exs[b][e2][d2][t]);
            fprintf(o, "\n");
        }
    fclose(o);
    if (!viol_examples.empty()) {
        std::string vp = prefix + "_violators.txt";
        FILE *v = fopen(vp.c_str(), "w");
        if (v) { for (u64 r : viol_examples) fprintf(v, "%llu\n", r); fclose(v); }
    }
}

static bool save_ckpt(const std::string &dir, int depth, u64 visited) {
#ifdef __linux__
    double t0 = now_s();
    std::string tmp = dir + "/state.tmp", fin = dir + "/state.bin";
    int fd = open(tmp.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0) { fprintf(stderr, "ckpt open failed\n"); return false; }
    u64 bytes = nwords * 8;
    if (ftruncate(fd, (off_t)bytes) != 0) { close(fd); return false; }
    const u64 CH = 1ULL << 28;
    u64 nch = (bytes + CH - 1) / CH;
    std::atomic<int> bad(0);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(32)
    for (long long c = 0; c < (long long)nch; c++) {
        u64 off = (u64)c * CH; u64 len = std::min(CH, bytes - off);
        const char *p = (const char*)st + off;
        while (len > 0) { ssize_t w = pwrite(fd, p, len, (off_t)off); if (w <= 0) { bad = 1; break; } p += w; off += w; len -= w; }
    }
    fsync(fd); close(fd);
    if (bad) { fprintf(stderr, "ckpt write failed\n"); return false; }
    std::string mt = dir + "/meta.tmp", mf = dir + "/meta.bin";
    FILE *m = fopen(mt.c_str(), "wb");
    if (!m) return false;
    u64 hdr[4] = {(u64)N, (u64)depth, visited, (u64)layer_counts.size()};
    fwrite(hdr, 8, 4, m);
    fwrite(layer_counts.data(), 8, layer_counts.size(), m);
    fwrite(layer_secs.data(), 8, layer_secs.size(), m);
    fwrite(hist, sizeof(hist), 1, m); fwrite(exs, sizeof(exs), 1, m); fwrite(exn, sizeof(exn), 1, m);
    fwrite(&viol_count, 8, 1, m);
    u64 nv = viol_examples.size(); fwrite(&nv, 8, 1, m); fwrite(viol_examples.data(), 8, nv, m);
    fclose(m);
    rename(tmp.c_str(), fin.c_str()); rename(mt.c_str(), mf.c_str());
    fprintf(stderr, "checkpoint saved at depth %d in %.0fs\n", depth, now_s() - t0);
    return true;
#else
    (void)dir; (void)depth; (void)visited; return false;
#endif
}
static bool load_ckpt(const std::string &dir, int &depth, u64 &visited) {
#ifdef __linux__
    std::string fin = dir + "/state.bin", mf = dir + "/meta.bin";
    FILE *m = fopen(mf.c_str(), "rb");
    if (!m) return false;
    u64 hdr[4];
    if (fread(hdr, 8, 4, m) != 4 || (int)hdr[0] != N) { fclose(m); return false; }
    depth = (int)hdr[1]; visited = hdr[2];
    layer_counts.resize(hdr[3]); layer_secs.resize(hdr[3]);
    if (fread(layer_counts.data(), 8, hdr[3], m) != hdr[3]) { fclose(m); return false; }
    if (fread(layer_secs.data(), 8, hdr[3], m) != hdr[3]) { fclose(m); return false; }
    if (fread(hist, sizeof(hist), 1, m) != 1 || fread(exs, sizeof(exs), 1, m) != 1 || fread(exn, sizeof(exn), 1, m) != 1) { fclose(m); return false; }
    u64 nv;
    if (fread(&viol_count, 8, 1, m) != 1 || fread(&nv, 8, 1, m) != 1) { fclose(m); return false; }
    viol_examples.resize(nv);
    if (nv && fread(viol_examples.data(), 8, nv, m) != nv) { fclose(m); return false; }
    fclose(m);
    int fd = open(fin.c_str(), O_RDONLY);
    if (fd < 0) return false;
    u64 bytes = nwords * 8; const u64 CH = 1ULL << 28; u64 nch = (bytes + CH - 1) / CH;
    std::atomic<int> bad(0);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(32)
    for (long long c = 0; c < (long long)nch; c++) {
        u64 off = (u64)c * CH; u64 len = std::min(CH, bytes - off);
        char *p = (char*)st + off;
        while (len > 0) { ssize_t w = pread(fd, p, len, (off_t)off); if (w <= 0) { bad = 1; break; } p += w; off += w; len -= w; }
    }
    close(fd);
    return !bad;
#else
    (void)dir; (void)depth; (void)visited; return false;
#endif
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: bfs3 N out_prefix [threads] [ckpt_dir] [ckpt_min_seconds] [resume]\n"); return 2; }
    N = atoi(argv[1]);
    std::string prefix = argv[2];
    if (argc > 3 && atoi(argv[3]) > 0) omp_set_num_threads(atoi(argv[3]));
    std::string ckdir = (argc > 4) ? argv[4] : "";
    double ck_min = (argc > 5) ? atof(argv[5]) : 1e18;
    int resume = (argc > 6) ? atoi(argv[6]) : 0;
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    total = FACT[N];
    nwords = (total + 31) / 32;
    fprintf(stderr, "n=%d states=%llu words=%llu (%.1f GB) threads=%d\n", N, total, nwords, nwords * 8.0 / 1e9, omp_get_max_threads());
#ifdef __linux__
    void *mem = mmap(nullptr, nwords * 8, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
    if (mem == MAP_FAILED) { fprintf(stderr, "mmap fail\n"); return 1; }
    madvise(mem, nwords * 8, MADV_HUGEPAGE);
    st = (std::atomic<u64>*)mem;
    #pragma omp parallel for schedule(static)
    for (long long wi = 0; wi < (long long)nwords; wi += 512) st[wi].store(0, std::memory_order_relaxed);   // first touch
#else
    st = (std::atomic<u64>*)calloc(nwords, sizeof(u64));
    if (!st) { fprintf(stderr, "alloc fail\n"); return 1; }
#endif
    int depth = 0; u64 visited = 0;
    bool resumed = false;
    if (resume && !ckdir.empty()) {
        resumed = load_ckpt(ckdir, depth, visited);
        fprintf(stderr, resumed ? "resumed at depth %d visited %llu\n" : "no usable checkpoint (%d %llu), starting fresh\n", depth, visited);
        if (!resumed) { depth = 0; visited = 0; layer_counts.clear(); layer_secs.clear(); memset(hist, 0, sizeof(hist)); memset(exn, 0, sizeof(exn)); viol_count = 0; viol_examples.clear(); }
    }
    if (!resumed) {
        int id[16]; for (int i = 0; i < N; i++) id[i] = i;
        u64 r0 = rankp(id);
        st[r0 >> 5].store(2ULL << (2 * (r0 & 31)));
    }
    u64 expect_cnt = resumed ? 0 : 1;   // count of the current layer if known (0 = unknown)
    bool dump_this = !resumed;
    while (true) {
        double tl = now_s();
        // ---- statistics pass over the current layer (states == 2)
        u64 cnt = 0;
        std::vector<std::vector<u64>> dumps(omp_get_max_threads());
        #pragma omp parallel
        {
            std::vector<u64> lh((size_t)MB * ME * MD, 0);
            std::vector<u64> lex((size_t)MB * ME * MD * 2, 0);
            std::vector<unsigned char> lexn((size_t)MB * ME * MD, 0);
            std::vector<u64> &mydump = dumps[omp_get_thread_num()];
            std::vector<u64> lviol; u64 lvc = 0;
            std::vector<u64> ltop;
            u64 lcnt = 0;
            #pragma omp for schedule(dynamic, 8192)
            for (long long wi = 0; wi < (long long)nwords; wi++) {
                u64 w = st[wi].load(std::memory_order_relaxed);
                u64 cur = (w >> 1) & ~w & M1;
                while (cur) {
                    int bit = __builtin_ctzll(cur); cur &= cur - 1;
                    u64 r = ((u64)wi << 5) + (bit >> 1);
                    lcnt++;
                    if (dump_this) mydump.push_back(r);
                    int arr[16], e[16], d[16], idx[16];
                    unrank(r, arr);
                    int k = 0;
                    for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; k++; } e[p] = v; idx[p] = p; }
                    std::sort(idx, idx + N, [&](int x, int y) { return e[x] > e[y]; });
                    for (int t = 0; t < N; t++) d[idx[t]] = (t < k) ? e[idx[t]] - N : e[idx[t]];
                    int bhi = (k >= 1) ? e[idx[k - 1]] : N;
                    int blo = (k < N) ? e[idx[k]] : 0;
                    int L = 0;
                    for (int i = 0; i < N; i++) { int ti = i + d[i]; for (int j = i + 1; j < N; j++) { int tj = j + d[j]; L += (tj < ti) + (tj - N > ti); } }
                    {   // obstructed near-top elements: deficit Delta = X - L small and waste above the residue minimum
                        int Xc = (N * N) / 4; int Dl = Xc - L; int wmin = 2 * (L % 3);
                        if ((Dl <= 8 || Dl == 10) && 3 * depth - L - wmin >= 6 && ltop.size() < 4000000) ltop.push_back(r | ((u64)depth << 56));
                    }
                    bool vio = false;
                    for (int b = blo; b <= bhi; b++) {
                        int a = N - b; int ab = a * b; int bumps = ab - L;
                        if (bumps >= 0 && bumps < ME && depth < MD) {
                            size_t ix = ((size_t)b * ME + bumps) * MD + depth;
                            if (lexn[ix] < 2) { lex[ix * 2 + lexn[ix]] = r; lexn[ix]++; }
                            lh[ix]++;
                        } else if (bumps < 0) { fprintf(stderr, "NEGATIVE bumps r=%llu b=%d L=%d\n", r, b, L); }
                        if (a >= 4 && b >= 4 && 3 * depth - ab > delta_of(ab)) vio = true;
                    }
                    if (vio) { lvc++; if (lviol.size() < 2000) lviol.push_back(r); }
                }
            }
            #pragma omp critical
            {
                cnt += lcnt; viol_count += lvc;
                if (!ltop.empty()) { FILE *tf = fopen((prefix + "_topobs.bin").c_str(), "ab"); if (tf) { fwrite(ltop.data(), 8, ltop.size(), tf); fclose(tf); } }
                for (u64 r : lviol) if (viol_examples.size() < 200000) viol_examples.push_back(r);
                for (int b = 0; b < MB; b++) for (int e2 = 0; e2 < ME; e2++) for (int d2 = 0; d2 < MD; d2++) {
                    size_t ix = ((size_t)b * ME + e2) * MD + d2;
                    if (lh[ix]) {
                        hist[b][e2][d2] += lh[ix];
                        for (int t = 0; t < lexn[ix] && exn[b][e2][d2] < EXN; t++) exs[b][e2][d2][exn[b][e2][d2]++] = lex[ix * 2 + t];
                    }
                }
            }
        }
        if (expect_cnt && cnt != expect_cnt) fprintf(stderr, "WARNING: layer count mismatch %llu vs %llu\n", cnt, expect_cnt);
        visited += cnt; layer_counts.push_back(cnt);
        if (dump_this && cnt > 0) {
            char nm[64]; snprintf(nm, sizeof(nm), "_layer%02d.bin", depth);
            FILE *df = fopen((prefix + nm).c_str(), "wb");
            if (df) { for (auto &v : dumps) if (!v.empty()) fwrite(v.data(), 8, v.size(), df); fclose(df); }
        }
        dumps.clear();
        fprintf(stderr, "n=%d depth %d: %llu states (cum %llu) violators so far %llu  t=%.0fs\n", N, depth, cnt, visited, viol_count, now_s());
        fflush(stderr);
        if (cnt == 0) { layer_secs.push_back(now_s() - tl); break; }
        // ---- expansion: mark unvisited neighbours of current states as next (with prefetch queue)
        #pragma omp parallel
        {
            const int QN = 256;                // power of two
            u64 qbuf[QN]; int qhead = 0, qlen = 0;
            auto process = [&](u64 q) {
                u64 qw = q >> 5; int sh = 2 * (int)(q & 31);
                u64 v = st[qw].load(std::memory_order_relaxed);
                if (((v >> sh) & 3) == 0) st[qw].fetch_or(1ULL << sh, std::memory_order_relaxed);
            };
            #pragma omp for schedule(dynamic, 2048)
            for (long long wi = 0; wi < (long long)nwords; wi++) {
                u64 w = st[wi].load(std::memory_order_relaxed);
                u64 cur = (w >> 1) & ~w & M1;
                while (cur) {
                    int bit = __builtin_ctzll(cur); cur &= cur - 1;
                    u64 r = ((u64)wi << 5) + (bit >> 1);
                    int arr[16], b[16];
                    unrank(r, arr);
                    for (int s = 0; s < N; s++) {
                        int p0 = s, p1 = s + 1, p2 = s + 2, p3 = s + 3;
                        if (p1 >= N) p1 -= N;
                        if (p2 >= N) p2 -= N;
                        if (p3 >= N) p3 -= N;
                        for (int dir = 0; dir < 2; dir++) {
                            memcpy(b, arr, sizeof(int) * N);
                            if (dir == 0) { b[p0] = arr[p1]; b[p1] = arr[p2]; b[p2] = arr[p3]; b[p3] = arr[p0]; }
                            else          { b[p0] = arr[p3]; b[p1] = arr[p0]; b[p2] = arr[p1]; b[p3] = arr[p2]; }
                            u64 q = rankp(b);
                            __builtin_prefetch(&st[q >> 5], 1, 1);
                            if (qlen == QN) { process(qbuf[qhead]); qbuf[qhead] = q; qhead = (qhead + 1) & (QN - 1); }
                            else { qbuf[(qhead + qlen) & (QN - 1)] = q; qlen++; }
                        }
                    }
                }
            }
            for (int t = 0; t < qlen; t++) process(qbuf[(qhead + t) & (QN - 1)]);
        }
        // ---- conversion: current(2)->done(3), next(1)->current(2); count the new layer
        u64 newcnt = 0;
        #pragma omp parallel for schedule(static) reduction(+:newcnt)
        for (long long wi = 0; wi < (long long)nwords; wi++) {
            u64 w = st[wi].load(std::memory_order_relaxed);
            if (!w) continue;
            u64 lo = w & M1, hi = (w >> 1) & M1;
            u64 is_next = lo & ~hi, is_cur = hi & ~lo, is_done = lo & hi;
            u64 nw = (is_done | is_cur) * 3 | (is_next << 1);
            st[wi].store(nw, std::memory_order_relaxed);
            newcnt += __builtin_popcountll(is_next);
        }
        depth++;
        expect_cnt = newcnt;
        dump_this = (newcnt <= DUMP_MAX);
        double secs = now_s() - tl;
        layer_secs.push_back(secs);
        fprintf(stderr, "   layer %d expanded+converted in %.0fs; next layer has %llu states\n", depth - 1, secs, newcnt);
        write_results(prefix, depth, visited, false);
        if (!ckdir.empty() && secs >= ck_min && newcnt > 0) save_ckpt(ckdir, depth, visited);
    }
    fprintf(stderr, "n=%d diameter=%d total=%llu complete=%d violators=%llu t=%.0fs\n", N, depth - 1, visited, (int)(visited == total), viol_count, now_s());
    write_results(prefix, depth, visited, true);
    return 0;
}
