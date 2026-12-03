// For every x in S_n: minimal-lift displacement data, admissible offset interval [blo,bhi],
// L(x), and exact d(x) (from BFS table).  Prints M(n,b) = max d over x in Adm(omega_b).
// Usage: adm_table N dist.bin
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
int main(int argc, char **argv) {
    N = atoi(argv[1]);
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    u64 total = FACT[N];
    std::vector<uint8_t> dist(total);
    FILE *f = fopen(argv[2], "rb");
    if (fread(dist.data(), 1, total, f) != total) { fprintf(stderr, "read fail\n"); return 1; }
    fclose(f);
    int X = N * N / 4;
    // per b: max d, count, max (3d - ab), and histogram over bumps e=ab-L of max d
    static u64 cnt[20];
    static int maxd[20], maxexc[20];
    static int maxd_by_bumps[20][200];  // [b][e] -> max d
    static u64 cnt_by_bumps[20][200];
    static u64 argmax[20];
    for (int b = 0; b < 20; b++) { maxd[b] = -1; maxexc[b] = -1000; for (int e = 0; e < 200; e++) maxd_by_bumps[b][e] = -1; }
    #pragma omp parallel
    {
        u64 lcnt[20] = {0}; int lmaxd[20], lmaxexc[20]; u64 largmax[20] = {0};
        static thread_local int lmb[20][200]; static thread_local u64 lcb[20][200];
        for (int b = 0; b < 20; b++) { lmaxd[b] = -1; lmaxexc[b] = -1000; for (int e = 0; e < 200; e++) { lmb[b][e] = -1; lcb[b][e] = 0; } }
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
            // crossing count
            int L = 0;
            for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
                for (int kk = -2; kk <= 2; kk++) {
                    int pj = j + kk * N; int tj = pj + d[j]; int ti = i + d[i];
                    if ((long long)(i - pj) * (ti - tj) < 0) L++;
                }
            }
            int dd = dist[r];
            for (int b = blo; b <= bhi; b++) {
                int a = N - b; int ab = a * b; int bumps = ab - L;
                if (bumps < 0) { fprintf(stderr, "negative bumps?? r=%lld b=%d L=%d\n", r, b, L); continue; }
                lcnt[b]++;
                if (dd > lmaxd[b]) { lmaxd[b] = dd; largmax[b] = r; }
                if (3 * dd - ab > lmaxexc[b]) lmaxexc[b] = 3 * dd - ab;
                if (bumps < 200) { if (dd > lmb[b][bumps]) lmb[b][bumps] = dd; lcb[b][bumps]++; }
            }
        }
        #pragma omp critical
        {
            for (int b = 0; b < 20; b++) {
                cnt[b] += lcnt[b];
                if (lmaxd[b] > maxd[b]) { maxd[b] = lmaxd[b]; argmax[b] = largmax[b]; }
                if (lmaxexc[b] > maxexc[b]) maxexc[b] = lmaxexc[b];
                for (int e = 0; e < 200; e++) { if (lmb[b][e] > maxd_by_bumps[b][e]) maxd_by_bumps[b][e] = lmb[b][e]; cnt_by_bumps[b][e] += lcb[b][e]; }
            }
        }
    }
    printf("n=%d X=%d D_formula=%d\n", N, X, (X + 4) / 3);
    printf("  b   a   ab  ceil(ab/3)  count        maxd  max(3d-ab)  argmax\n");
    for (int b = 0; b <= N; b++) {
        int a = N - b;
        int arr[16]; unrank(argmax[b], arr);
        printf("%3d %3d %4d %6d %12llu %6d %8d    [", b, a, a * b, (a * b + 2) / 3, cnt[b], maxd[b], maxexc[b]);
        for (int i = 0; i < N; i++) printf("%d%s", arr[i], i + 1 < N ? "," : "");
        printf("]\n");
    }
    printf("max d by number of bumps e (for each b): e:maxd(count)\n");
    for (int b = 0; b <= N; b++) {
        int a = N - b;
        printf("b=%d ab=%d:", b, a * b);
        for (int e = 0; e < 200; e++) if (maxd_by_bumps[b][e] >= 0) printf(" %d:%d(%llu)", e, maxd_by_bumps[b][e], cnt_by_bumps[b][e]);
        printf("\n");
    }
    return 0;
}
