// Split a bfs3 *_topobs.bin dump by deficit Delta = X - L; write the entries with Delta <= DMAX to
// <out>_d<Delta>.bin and print counts by (Delta, k).
// Usage: topobs_filter N in.bin out_prefix [DMAX=7]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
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
static inline int Lof(const int *arr) {
    int e[16], d[16], idx[16]; int k = 0;
    for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; k++; } e[p] = v; idx[p] = p; }
    std::sort(idx, idx + N, [&](int x, int y) { return e[x] > e[y]; });
    for (int t = 0; t < N; t++) d[idx[t]] = (t < k) ? e[idx[t]] - N : e[idx[t]];
    int L = 0;
    for (int i = 0; i < N; i++) { int ti = i + d[i]; for (int j = i + 1; j < N; j++) { int tj = j + d[j]; L += (tj < ti) + (tj - N > ti); } }
    return L;
}
int main(int argc, char **argv) {
    N = atoi(argv[1]);
    int DMAX = (argc > 4) ? atoi(argv[4]) : 7;
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    FILE *f = fopen(argv[2], "rb");
    if (!f) return 1;
    int X = N * N / 4;
    std::vector<std::vector<u64>> out(DMAX + 1);
    static u64 cnt[64][8];
    std::vector<u64> buf(1 << 22);
    size_t got;
    while ((got = fread(buf.data(), 8, buf.size(), f)) > 0) {
        #pragma omp parallel
        {
            std::vector<std::vector<u64>> lo(DMAX + 1);
            u64 lc[64][8]; memset(lc, 0, sizeof(lc));
            #pragma omp for schedule(static)
            for (long long i = 0; i < (long long)got; i++) {
                u64 v = buf[i]; u64 r = v & ((1ULL << 56) - 1); int d = (int)(v >> 56);
                int arr[16]; unrank(r, arr);
                int L = Lof(arr); int Dl = X - L; int wmin = 2 * (L % 3); int k = (3 * d - L - wmin) / 6;
                if (Dl >= 0 && Dl < 64 && k >= 0 && k < 8) lc[Dl][k]++;
                if (Dl >= 0 && Dl <= DMAX) lo[Dl].push_back(v);
            }
            #pragma omp critical
            {
                for (int a = 0; a < 64; a++) for (int b = 0; b < 8; b++) cnt[a][b] += lc[a][b];
                for (int a = 0; a <= DMAX; a++) out[a].insert(out[a].end(), lo[a].begin(), lo[a].end());
            }
        }
    }
    fclose(f);
    for (int a = 0; a < 64; a++) for (int b = 0; b < 8; b++) if (cnt[a][b]) printf("Delta=%d k=%d: %llu\n", a, b, cnt[a][b]);
    for (int a = 0; a <= DMAX; a++) if (!out[a].empty()) {
        std::sort(out[a].begin(), out[a].end());
        std::string p = std::string(argv[3]) + "_d" + std::to_string(a) + ".bin";
        FILE *o = fopen(p.c_str(), "wb"); fwrite(out[a].data(), 8, out[a].size(), o); fclose(o);
    }
    return 0;
}
