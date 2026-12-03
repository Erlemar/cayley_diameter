// Random dense perturbations of a rotation: x = rho_b * pi, pi = product of random permutations of consecutive
// blocks (block sizes drawn from 1..maxBlock, size 1 = untouched token).
// For each sample: L, E = X - L, least T >= f(L) (step 2, up to D + 4) with a monotone word in a binary lift of
// excess <= maxExcess (an upper bound for d; exact when T = f(L)).  Reports the distribution of the slack
//     slack = (E + delta(X)) - W,   W = 3T - L,
// and prints every sample with slack < 6 (the bound is tight or nearly tight) or with no word <= D.
// usage: dense_scan N b samples seed maxBlock maxnodes [maxExcess=1] [freeProb%=30]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <random>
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
    N = atoi(argv[1]); int b = atoi(argv[2]); long long samples = atoll(argv[3]); unsigned seed = (unsigned)atoi(argv[4]);
    int maxBlock = atoi(argv[5]); unsigned long long maxnodes = strtoull(argv[6], 0, 10);
    int maxEx = (argc > 7) ? atoi(argv[7]) : 1; int freeP = (argc > 8) ? atoi(argv[8]) : 30;
    int X = N * N / 4, D = (X + 4) / 3; int delta = (X % 3 == 0) ? 3 : (X % 3 == 1 ? 2 : 4);
    static long long hist[64]; static long long none = 0, limit = 0; long long tested = 0;
    static long long byE[64][3];   // per E: count, min slack, number with slack<6
    for (int i = 0; i < 64; i++) byE[i][1] = 1000;
    #pragma omp parallel
    {
        MonoSearch MS;
        std::mt19937 rng(seed + 7919u * (unsigned)omp_get_thread_num());
        #pragma omp for schedule(dynamic, 4)
        for (long long it = 0; it < samples; it++) {
            int pi[32]; int pos = 0;
            while (pos < N) {
                int sz = 1 + (int)(rng() % (unsigned)maxBlock); if (pos + sz > N) sz = N - pos;
                bool keep = ((int)(rng() % 100) < freeP);
                std::vector<int> blk(sz); for (int i = 0; i < sz; i++) blk[i] = pos + i;
                if (!keep && sz > 1) std::shuffle(blk.begin(), blk.end(), rng);
                for (int i = 0; i < sz; i++) pi[pos + i] = blk[i];
                pos += sz;
            }
            int arr[32]; for (int p = 0; p < N; p++) arr[p] = (pi[p] + b) % N;
            int L = Lmin_of(arr); int E = X - L;
            if (E < 0 || E > 63) continue;
            int fl = (L + 2 * (L % 3)) / 3;
            int Tfound = -1, ex = 0, m1 = 0; bool lim = false;
            for (int T = fl; T <= D + 4; T += 2) {
                int r = MS.test(arr, N, T, maxnodes, maxEx, &ex, &m1);
                if (r == 1) { Tfound = T; break; }
                if (r == -1) { lim = true; break; }
            }
            #pragma omp critical
            {
                tested++;
                if (Tfound < 0) { if (lim) limit++; else none++;
                    printf("%s E=%d L=%d f=%d arr=", lim ? "LIMIT" : "NONE", E, L, fl); for (int p = 0; p < N; p++) printf("%d%s", arr[p], p + 1 < N ? "," : "\n"); }
                else {
                    int W = 3 * Tfound - L; int slack = E + delta - W; int si = slack; if (si < 0) si = 0; if (si > 63) si = 63;
                    hist[si]++;
                    byE[E][0]++; if (slack < byE[E][1]) byE[E][1] = slack; if (slack < 6) byE[E][2]++;
                    if (slack < 0 || (slack < 3 && E >= 6)) { printf("TIGHT slack=%d E=%d L=%d T=%d D=%d arr=", slack, E, L, Tfound, D); for (int p = 0; p < N; p++) printf("%d%s", arr[p], p + 1 < N ? "," : "\n"); }
                }
            }
        }
    }
    printf("N=%d b=%d X=%d D=%d delta=%d samples tested=%lld  no word<=D+4: %lld  node limit: %lld\n", N, b, X, D, delta, tested, none, limit);
    printf("slack histogram (slack = E + delta - W, must be >= 0):");
    for (int i = 0; i < 64; i++) if (hist[i]) printf(" %d:%lld", i, hist[i]);
    printf("\n  E   count  min slack  #slack<6\n");
    for (int e = 0; e < 64; e++) if (byE[e][0]) printf("%3d %7lld %6lld %8lld\n", e, byE[e][0], byE[e][1], byE[e][2]);
    return 0;
}
