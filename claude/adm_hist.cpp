// Full histogram hist[b][e][d] over x in Adm_n(omega_b): e = ab - L(x) bumps, d = exact distance.
// Usage: adm_hist N dist.bin out.txt
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>
typedef unsigned long long u64;
static int N;
static u64 FACT[21];
static inline void unrank(u64 r, int *arr) {
    int avail[16];
    for (int i = 0; i < N; i++) avail[i] = i;
    int m = N;
    for (int i = 0; i < N; i++) {
        u64 f = FACT[N - 1 - i];
        int d = (int)(r / f); r -= d * f;
        arr[i] = avail[d];
        for (int j = d; j < m - 1; j++) avail[j] = avail[j + 1];
        m--;
    }
}
#define MB 16
#define ME 64
#define MD 24
int main(int argc, char **argv) {
    N = atoi(argv[1]);
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    u64 total = FACT[N];
    std::vector<uint8_t> dist(total);
    FILE *f = fopen(argv[2], "rb");
    if (fread(dist.data(), 1, total, f) != total) { fprintf(stderr, "read fail\n"); return 1; }
    fclose(f);
    static u64 hist[MB][ME][MD];
    #pragma omp parallel
    {
        static thread_local u64 lh[MB][ME][MD];
        memset(lh, 0, sizeof(lh));
        #pragma omp for schedule(dynamic, 65536)
        for (long long r = 0; r < (long long)total; r++) {
            int arr[16], e[16], d[16], idx[16];
            unrank((u64)r, arr);
            int k = 0;
            for (int p = 0; p < N; p++) { e[p] = ((arr[p] - p) % N + N) % N; if (arr[p] < p) k++; idx[p] = p; }
            std::sort(idx, idx + N, [&](int x, int y) { return e[x] > e[y]; });
            for (int t = 0; t < N; t++) d[idx[t]] = (t < k) ? e[idx[t]] - N : e[idx[t]];
            int bhi = (k >= 1) ? e[idx[k - 1]] : N;
            int blo = (k < N) ? e[idx[k]] : 0;
            int L = 0;
            for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++)
                for (int kk = -2; kk <= 2; kk++) {
                    int pj = j + kk * N; int tj = pj + d[j]; int ti = i + d[i];
                    if ((long long)(i - pj) * (ti - tj) < 0) L++;
                }
            int dd = dist[r];
            for (int b = blo; b <= bhi; b++) {
                int a = N - b; int bumps = a * b - L;
                if (b < MB && bumps >= 0 && bumps < ME && dd < MD) lh[b][bumps][dd]++;
            }
        }
        #pragma omp critical
        for (int b = 0; b < MB; b++) for (int e2 = 0; e2 < ME; e2++) for (int d2 = 0; d2 < MD; d2++) hist[b][e2][d2] += lh[b][e2][d2];
    }
    FILE *o = fopen(argv[3], "w");
    for (int b = 0; b <= N; b++) for (int e2 = 0; e2 < ME; e2++) for (int d2 = 0; d2 < MD; d2++)
        if (hist[b][e2][d2]) fprintf(o, "%d %d %d %llu\n", b, e2, d2, hist[b][e2][d2]);
    fclose(o);
    return 0;
}
