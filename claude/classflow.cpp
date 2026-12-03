// Class-flow lower bound for the wrapped 4-cycle word metric when 3 | n.
//
// Cut p = between cyclic positions p and p+1.  A move on the window (i,i+1,i+2,i+3) performs one adjacent
// swap at each of the cuts i, i+1, i+2: one cut of each class mod 3.  For a word of m moves with affine lift w,
// (number of swaps at cut p) >= phi_w(p) = number of tokens crossing cut p rightwards in w, hence
//     m >= Phi_k(w) = sum_{p = k mod 3} phi_w(p)   for k = 0,1,2,   3m >= l(w),   m = l(w) mod 2.
// It suffices to minimise over binary lifts (each token displacement e_i or e_i - n, exactly K tokens "left").
//
// Modes:
//   classflow exhaustive N dist.bin      : all x in S_N; checks LB <= d and prints the distribution of d - LB
//   classflow climb N iters seed [restarts]: hill-climb on x maximising LB(x); prints the best found
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <random>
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
// returns the class-flow lower bound; optionally the best left-set mask and its (Phi, l)
static int lb_classflow(const int *arr, int n, int *out_info = nullptr) {
    int e[32], rc[32][3];
    int K = 0, par = 0;
    for (int p = 0; p < n; p++) { int v = arr[p] - p; if (v < 0) { v += n; K++; } e[p] = v; }
    // parity of the permutation
    { bool seen[32] = {false}; int cyc = 0; for (int i = 0; i < n; i++) if (!seen[i]) { cyc++; int j = i; while (!seen[j]) { seen[j] = true; j = arr[j]; } } par = (n - cyc) & 1; }
    int tot[3] = {0, 0, 0};
    for (int p = 0; p < n; p++) {
        int t = e[p] / 3, eps = e[p] % 3;
        for (int k = 0; k < 3; k++) rc[p][k] = t;
        if (eps >= 1) rc[p][p % 3]++;
        if (eps == 2) rc[p][(p + 1) % 3]++;
        for (int k = 0; k < 3; k++) tot[k] += rc[p][k];
    }
    int best = 1 << 30; int binfo[5] = {0, 0, 0, 0, 0};
    if (K == 0) { if (out_info) memset(out_info, 0, 5 * sizeof(int)); return 0; }
    // enumerate K-subsets S (left movers) of n tokens
    unsigned long long S = (1ULL << K) - 1, lim = 1ULL << n;
    while (S < lim) {
        int ph[3] = {tot[0], tot[1], tot[2]};
        unsigned long long m = S;
        while (m) { int i = __builtin_ctzll(m); m &= m - 1; ph[0] -= rc[i][0]; ph[1] -= rc[i][1]; ph[2] -= rc[i][2]; }
        int mx = std::max(ph[0], std::max(ph[1], ph[2]));
        int m1 = mx + (((mx ^ par) & 1) ? 1 : 0);
        if (m1 < best) {
            // exact crossing number of this lift
            int d[32];
            for (int i = 0; i < n; i++) d[i] = ((S >> i) & 1) ? e[i] - n : e[i];
            int L = 0;
            for (int i = 0; i < n; i++) { int ti = i + d[i]; for (int j = i + 1; j < n; j++) {
                int tj = j + d[j];
                for (int k = -2; k <= 2; k++) { long long a = i - (j + k * n), b = ti - (tj + k * n); if (a * b < 0) L++; }
            } }
            int need = std::max(mx, (L + 2) / 3);
            if ((need ^ par) & 1) need++;
            if (need < best) { best = need; binfo[0] = ph[0]; binfo[1] = ph[1]; binfo[2] = ph[2]; binfo[3] = L; binfo[4] = (int)(S & 0x7fffffff); }
        }
        // Gosper's hack
        unsigned long long c = S & (~S + 1), r = S + c;
        S = (((r ^ S) >> 2) / c) | r;
    }
    if (out_info) memcpy(out_info, binfo, sizeof(binfo));
    return best;
}
int main(int argc, char **argv) {
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    std::string mode = argv[1];
    N = atoi(argv[2]);
    int X = N * N / 4, Dn = (X + 4) / 3;
    if (mode == "exhaustive") {
        u64 total = FACT[N];
        std::vector<uint8_t> dist(total);
        FILE *f = fopen(argv[3], "rb"); if (fread(dist.data(), 1, total, f) != total) return 1; fclose(f);
        static u64 hist[64]; u64 bad = 0; int maxlb = 0;
        static u64 tight_by_d[64], cnt_by_d[64];
        #pragma omp parallel
        {
            u64 lh[64] = {0}, lt[64] = {0}, lc[64] = {0}; u64 lbad = 0; int lmax = 0;
            #pragma omp for schedule(dynamic, 4096)
            for (long long r = 0; r < (long long)total; r++) {
                int arr[16]; unrank((u64)r, arr);
                int lb = lb_classflow(arr, N);
                int d = dist[r];
                if (lb > d) lbad++;
                else lh[d - lb]++;
                lc[d]++; if (lb == d) lt[d]++;
                if (lb > lmax) lmax = lb;
            }
            #pragma omp critical
            { for (int i = 0; i < 64; i++) { hist[i] += lh[i]; tight_by_d[i] += lt[i]; cnt_by_d[i] += lc[i]; } bad += lbad; if (lmax > maxlb) maxlb = lmax; }
        }
        printf("N=%d D=%d  max class-flow LB over S_N = %d   violations(LB > d) = %llu\n", N, Dn, maxlb, bad);
        for (int i = 0; i < 64; i++) if (hist[i]) printf("   d - LB = %d : %llu\n", i, hist[i]);
        for (int i = 0; i < 64; i++) if (cnt_by_d[i]) printf("   d=%d: %llu perms, LB tight for %llu\n", i, cnt_by_d[i], tight_by_d[i]);
        return 0;
    }
    if (mode == "climb") {
        long long iters = atoll(argv[3]); unsigned seed = (unsigned)atoi(argv[4]);
        int restarts = (argc > 5) ? atoi(argv[5]) : omp_get_max_threads();
        int gbest = -1; std::vector<int> gx(N);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int rs = 0; rs < restarts; rs++) {
            std::mt19937 rng(seed * 7919u + rs);
            int arr[32];
            for (int i = 0; i < N; i++) arr[i] = i;
            // random start: mix of a rotation by a random offset and random transpositions
            int b = (int)(rng() % N);
            for (int i = 0; i < N; i++) arr[i] = (i + b) % N;
            int nt = (int)(rng() % (N));
            for (int t = 0; t < nt; t++) { int i = rng() % N, j = rng() % N; std::swap(arr[i], arr[j]); }
            int cur = lb_classflow(arr, N);
            for (long long it = 0; it < iters; it++) {
                int i = rng() % N, j = rng() % N; if (i == j) continue;
                std::swap(arr[i], arr[j]);
                int v = lb_classflow(arr, N);
                if (v >= cur) cur = v; else std::swap(arr[i], arr[j]);
                #pragma omp critical
                if (cur > gbest) { gbest = cur; for (int q = 0; q < N; q++) gx[q] = arr[q];
                    int info[5]; lb_classflow(arr, N, info);
                    printf("N=%d new best LB=%d (D=%d) Phi=(%d,%d,%d) L=%d x=[", N, cur, Dn, info[0], info[1], info[2], info[3]);
                    for (int q = 0; q < N; q++) printf("%d%s", arr[q], q + 1 < N ? "," : ""); printf("]\n"); fflush(stdout); }
            }
        }
        printf("N=%d best class-flow LB found = %d, D(N) = %d\n", N, gbest, Dn);
        return 0;
    }
    return 2;
}
