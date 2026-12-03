// Single clusters on a rotation: x = rho_b * pi, pi any permutation of the first m positions.
// For each pi: L = minimal lift length, e = ab - L (grid of offset b), and the least T (from f(L), step 2, up
// to Tmax) for which a monotone word of exactly T moves exists in a binary lift of excess <= maxExcess.
// That T is an upper bound for d(x); it equals d(x) whenever T = f(L).
// Output: histogram of k = (W - Wmin)/6 by e, with W = 3T - L, and the list of clusters with k >= 1 and small e.
// usage: cluster_scan N b m maxnodes [maxExcess=1] [listEmax=6]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>
#include "mono_search.h"
static int N;
static int Lmin_of(const int *arr) {
    int e[32], d[32], idx[32]; int k = 0;
    for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; k++; } e[p] = v; idx[p] = p; }
    std::sort(idx, idx + N, [&](int x, int y) { return e[x] > e[y]; });
    for (int t = 0; t < N; t++) d[idx[t]] = (t < k) ? e[idx[t]] - N : e[idx[t]];
    int L = 0;
    for (int i = 0; i < N; i++) { int ti = i + d[i]; for (int j = i + 1; j < N; j++) { int tj = j + d[j]; L += (tj < ti) + (tj - N > ti); } }
    return L;
}
int main(int argc, char **argv) {
    N = atoi(argv[1]); int b = atoi(argv[2]), a = N - b; int m = atoi(argv[3]);
    unsigned long long maxnodes = strtoull(argv[4], 0, 10);
    int maxEx = (argc > 5) ? atoi(argv[5]) : 1;
    int listE = (argc > 6) ? atoi(argv[6]) : 6;
    std::vector<std::vector<int> > perms;
    { std::vector<int> p(m); for (int i = 0; i < m; i++) p[i] = i; do { perms.push_back(p); } while (std::next_permutation(p.begin(), p.end())); }
    int X = N * N / 4, D = (X + 4) / 3;
    static long long hist[64][6];   // by e: k = 0,1,2,3+, not found <= D+2, node limit
    #pragma omp parallel
    {
        MonoSearch MS;
        #pragma omp for schedule(dynamic, 8)
        for (long long idx = 0; idx < (long long)perms.size(); idx++) {
            const std::vector<int> &pi = perms[idx];
            // skip pi that fix the first or last position of the window (they are clusters of a smaller window)
            if (m > 1 && (pi[0] == 0 || pi[m - 1] == m - 1)) continue;
            int arr[32];
            for (int p = 0; p < N; p++) { int v = (p < m) ? pi[p] : p; arr[p] = (v + b) % N; }
            int L = Lmin_of(arr);
            int e = a * b - L;
            if (e < 0 || e > 63) continue;
            int fl = (L + 2 * (L % 3)) / 3;
            int col = 4; int Tfound = -1; int ex = 0, m1 = 0;
            for (int T = fl; T <= D + 2; T += 2) {
                int r = MS.test(arr, N, T, maxnodes, maxEx, &ex, &m1);
                if (r == 1) { Tfound = T; int k = (T - fl) / 2; col = k > 3 ? 3 : k; break; }
                if (r == -1) { col = 5; break; }
            }
            #pragma omp critical
            {
                hist[e][col]++;
                if ((col >= 1) && e <= listE) {
                    printf("EXCESS e=%d L=%d T=%d f=%d col=%d pi=", e, L, Tfound, fl, col);
                    for (int i = 0; i < m; i++) printf("%d%s", pi[i], i + 1 < m ? "," : "");
                    printf("\n");
                }
            }
        }
    }
    printf("N=%d grid (%d,%d) window m=%d (clusters moving both ends of the window), D=%d\n", N, a, b, m, D);
    printf("  e     k=0     k=1     k=2    k=3+   none<=D+2  nodelimit\n");
    for (int e = 0; e < 64; e++) { long long s = 0; for (int c = 0; c < 6; c++) s += hist[e][c]; if (!s) continue;
        printf("%3d %7lld %7lld %7lld %7lld %7lld %7lld\n", e, hist[e][0], hist[e][1], hist[e][2], hist[e][3], hist[e][4], hist[e][5]); }
    return 0;
}
