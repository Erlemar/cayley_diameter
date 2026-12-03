// Exhaustive BFS of Cay(S_n, wrapped consecutive 4-cycles, both directions) with 2 bits per state,
// plus on-the-fly histogram hist[b][e][d]:
//   x in Adm_n(omega_b)  (b in the admissible offset interval of x),
//   e = a*b - L(x)  (bumps; L = cyclic adjacent-transposition length), d = exact distance.
// States: 0 unvisited, 1 next, 2 current, 3 done.  Usage: bfs2 N out_hist.txt [threads]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <omp.h>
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
int main(int argc, char **argv) {
    N = atoi(argv[1]);
    if (argc > 3) omp_set_num_threads(atoi(argv[3]));
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    u64 total = FACT[N];
    u64 nwords = (total + 31) / 32;
    std::atomic<u64> *st = (std::atomic<u64>*)calloc(nwords, sizeof(u64));
    if (!st) { fprintf(stderr, "alloc fail\n"); return 1; }
    static u64 hist[MB][ME][MD];
    static u64 argex[MB][ME][MD];   // one example rank per cell
    auto t0 = std::chrono::steady_clock::now();
    {   // identity
        int id[16]; for (int i = 0; i < N; i++) id[i] = i;
        u64 r0 = rankp(id);
        st[r0 >> 5].store(2ULL << (2 * (r0 & 31)));
    }
    int depth = 0; u64 visited = 0;
    std::vector<u64> layer_counts;
    const u64 M1 = 0x5555555555555555ULL;
    while (true) {
        // ---- histogram + count for the current layer (states == 2)
        u64 cnt = 0;
        #pragma omp parallel
        {
            std::vector<u64> lh((size_t)MB * ME * MD, 0), lex((size_t)MB * ME * MD, 0);
            u64 lcnt = 0;
            #pragma omp for schedule(dynamic, 4096)
            for (long long wi = 0; wi < (long long)nwords; wi++) {
                u64 w = st[wi].load(std::memory_order_relaxed);
                u64 cur = (w >> 1) & ~w & M1;
                while (cur) {
                    int bit = __builtin_ctzll(cur); cur &= cur - 1;
                    u64 r = ((u64)wi << 5) + (bit >> 1);
                    lcnt++;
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
                    for (int b = blo; b <= bhi; b++) {
                        int bumps = (N - b) * b - L;
                        if (bumps >= 0 && bumps < ME && depth < MD) {
                            size_t ix = ((size_t)b * ME + bumps) * MD + depth;
                            if (!lh[ix]) lex[ix] = r;
                            lh[ix]++;
                        } else if (bumps < 0) { fprintf(stderr, "NEGATIVE bumps r=%llu b=%d L=%d\n", r, b, L); }
                    }
                }
            }
            #pragma omp critical
            {
                cnt += lcnt;
                for (int b = 0; b < MB; b++) for (int e2 = 0; e2 < ME; e2++) for (int d2 = 0; d2 < MD; d2++) {
                    size_t ix = ((size_t)b * ME + e2) * MD + d2;
                    if (lh[ix]) {
                        if (!hist[b][e2][d2]) argex[b][e2][d2] = lex[ix];
                        hist[b][e2][d2] += lh[ix];
                    }
                }
            }
        }
        visited += cnt; layer_counts.push_back(cnt);
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        fprintf(stderr, "n=%d depth %d: %llu states (cum %llu) elapsed %.0fs\n", N, depth, cnt, visited, el);
        fflush(stderr);
        if (cnt == 0) break;
        // ---- expansion: mark unvisited neighbours of current states as next
        #pragma omp parallel for schedule(dynamic, 4096)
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
                        u64 qw = q >> 5; int sh = 2 * (int)(q & 31);
                        u64 v = st[qw].load(std::memory_order_relaxed);
                        if (((v >> sh) & 3) == 0) st[qw].fetch_or(1ULL << sh, std::memory_order_relaxed);
                    }
                }
            }
        }
        // ---- conversion: current(2)->done(3), next(1)->current(2)
        #pragma omp parallel for schedule(static)
        for (long long wi = 0; wi < (long long)nwords; wi++) {
            u64 w = st[wi].load(std::memory_order_relaxed);
            if (!w) continue;
            u64 lo = w & M1, hi = (w >> 1) & M1;
            u64 is_next = lo & ~hi, is_cur = hi & ~lo, is_done = lo & hi;
            u64 nw = (is_done | is_cur) * 3 | (is_next << 1);
            st[wi].store(nw, std::memory_order_relaxed);
        }
        depth++;
    }
    fprintf(stderr, "n=%d diameter=%d total=%llu complete=%d\n", N, depth - 1, visited, (int)(visited == total));
    FILE *o = fopen(argv[2], "w");
    fprintf(o, "# n=%d diameter=%d visited=%llu total=%llu complete=%d\n# layers:", N, depth - 1, visited, total, (int)(visited == total));
    for (u64 c : layer_counts) fprintf(o, " %llu", c);
    fprintf(o, "\n");
    for (int b = 0; b <= N; b++) for (int e2 = 0; e2 < ME; e2++) for (int d2 = 0; d2 < MD; d2++)
        if (hist[b][e2][d2]) fprintf(o, "%d %d %d %llu %llu\n", b, e2, d2, hist[b][e2][d2], argex[b][e2][d2]);
    fclose(o);
    return 0;
}
