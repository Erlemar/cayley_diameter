// Test of the "best offset" bound on exact distance tables (n <= 12):
//   for every x, with B(x) = [e_(K+1), e_(K)] the interval of admissible offsets and b* the element of B(x)
//   closest to n/2,   d(x) <= floor((b*(n-b*) + 4)/3)   whenever min(b*, n-b*) >= MINB.
// Also reports, per b*, the maximum distance and the count of elements attaining the bound.
// usage: fstar N dist.bin [MINB=4]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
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
int main(int argc, char **argv) {
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    N = atoi(argv[1]);
    int MINB = (argc > 3) ? atoi(argv[3]) : 4;
    u64 total = FACT[N];
    std::vector<uint8_t> dist(total);
    FILE *f = fopen(argv[2], "rb"); if (!f || fread(dist.data(), 1, total, f) != total) { printf("cannot read table\n"); return 1; } fclose(f);
    static u64 cnt[32], viol[32], tight[32]; static int maxd[32];
    u64 thin_cnt = 0; int thin_maxd = 0;
    #pragma omp parallel
    {
        u64 lc[32] = {0}, lv[32] = {0}, lt[32] = {0}; int lm[32] = {0}; u64 ltc = 0; int ltm = 0;
        #pragma omp for schedule(dynamic, 4096)
        for (long long r = 0; r < (long long)total; r++) {
            int arr[16], e[16]; unrank((u64)r, arr);
            int K = 0;
            for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; K++; } e[p] = v; }
            std::sort(e, e + N, [](int x, int y) { return x > y; });
            int hi = (K > 0) ? e[K - 1] : N, lo = (K < N) ? e[K] : 0;
            // closest to N/2 within [lo, hi]
            int best = lo; int bestv = -1;
            for (int b = lo; b <= hi; b++) { int v = b * (N - b); if (v > bestv) { bestv = v; best = b; } }
            int d = dist[r];
            int mn = std::min(best, N - best);
            if (mn < MINB) { ltc++; if (d > ltm) ltm = d; continue; }
            int bound = (bestv + 4) / 3;
            lc[best]++; if (d > lm[best]) lm[best] = d;
            if (d > bound) lv[best]++;
            if (d == bound) lt[best]++;
        }
        #pragma omp critical
        { for (int i = 0; i < 32; i++) { cnt[i] += lc[i]; viol[i] += lv[i]; tight[i] += lt[i]; if (lm[i] > maxd[i]) maxd[i] = lm[i]; } thin_cnt += ltc; if (ltm > thin_maxd) thin_maxd = ltm; }
    }
    int X = (N * N) / 4, D = (X + 4) / 3;
    printf("N=%d D=%d  best-offset bound, offsets with min(a,b) >= %d\n", N, D, MINB);
    u64 tv = 0;
    for (int b = 0; b <= N; b++) if (cnt[b]) {
        printf("  b*=%2d a*=%2d bound=%2d  elements=%llu  max d=%d  at bound=%llu  violations=%llu\n", b, N - b, (b * (N - b) + 4) / 3, cnt[b], maxd[b], tight[b], viol[b]);
        tv += viol[b];
    }
    printf("  thin (min(a*,b*) < %d): elements=%llu  max d=%d\n", MINB, thin_cnt, thin_maxd);
    printf("  total violations: %llu\n", tv);
    return 0;
}
