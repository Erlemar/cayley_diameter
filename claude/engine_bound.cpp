// Optimistic "engine" bound against exact distances.
// For a binary lift w of x:  code c_p = number of later smaller tokens,  dual code c*_p = number of earlier larger.
//   UJ(w) = sum_p (-c_p mod 3),   UK(w) = sum_p (-c*_p mod 3).
// If every needed residue unit could be delivered in pairs by moves of type -1 (one unit to each of two tokens,
// waste 2 per move), the total waste in the lift would be  Imin(U) = U if U even, U + 3 if U odd, and
//   Wengine(x) = min over binary lifts w with l(w) <= L + 2*maxExcess, over the two engines, of (l(w) - L) + Imin(U).
// This program compares Wengine with the true waste W = 3d - L and with the budget 3D - L.
//   under   : Wengine <  W      (the optimistic count is not achievable: pairing must fail somewhere)
//   exact   : Wengine == W
//   over    : Wengine >  W      (the engine is not optimal for x)
//   overD   : L + Wengine > 3D  (the engine bound would not prove d <= D for x)
// usage: engine_bound N dist.bin [maxExcess=2] [stride=1]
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
    u64 total = FACT[N];
    std::vector<uint8_t> dist(total);
    FILE *f = fopen(argv[2], "rb"); if (!f || fread(dist.data(), 1, total, f) != total) { printf("cannot read table\n"); return 1; } fclose(f);
    int maxEx = (argc > 3) ? atoi(argv[3]) : 2;
    long long stride = (argc > 4) ? atoll(argv[4]) : 1;
    int offs = (argc > 5) ? atoi(argv[5]) : -1;
    int X = (N * N) / 4, D = (X + 4) / 3;
    // per deficit E: tested, under, exact, over, overD, and overD restricted to d >= D-1
    static u64 res[80][6];
    static u64 gapHist[40];           // Wengine - W  (clamped to [-10, 28]) index +10
    std::vector<u64> badr;
    #pragma omp parallel
    {
        std::vector<u64> lr(80 * 6, 0), lg(40, 0), lb;
        #pragma omp for schedule(dynamic, 512)
        for (long long r = 1; r < (long long)total; r++) {
            if (stride > 1 && r % stride) continue;
            int arr[16], e[16]; unrank((u64)r, arr);
            int K = 0;
            for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; K++; } e[p] = v; }
            if (offs >= 0) { int se[16]; for (int p = 0; p < N; p++) se[p] = e[p]; std::sort(se, se + N, [](int x, int y) { return x > y; });
                int hi = (K > 0) ? se[K - 1] : N, lo = (K < N) ? se[K] : 0; if (offs < lo || offs > hi) continue; }
            int d0 = dist[r];
            int best = 1 << 30, Lmin = 1 << 30;
            // first pass: Lmin
            std::vector<std::pair<int, unsigned> > lifts;
            unsigned top = 1u << N;
            for (unsigned m = 0; m < top; m++) {
                if (__builtin_popcount(m) != K) continue;
                int t[16];
                for (int p = 0; p < N; p++) t[p] = p + e[p] - (((m >> p) & 1) ? N : 0);
                int l = 0;
                for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
                    int Dd = t[i] - t[j];
                    if (Dd > 0) l += (Dd - 1) / N + 1; else if (Dd < 0) l += (-Dd - 1) / N;
                }
                if (l < Lmin) Lmin = l;
                lifts.push_back(std::make_pair(l, m));
            }
            for (size_t ii = 0; ii < lifts.size(); ii++) {
                int l = lifts[ii].first; unsigned m = lifts[ii].second;
                if (l > Lmin + 2 * maxEx) continue;
                int t[16];
                for (int p = 0; p < N; p++) t[p] = p + e[p] - (((m >> p) & 1) ? N : 0);
                int UJ = 0, UK = 0;
                for (int p = 0; p < N; p++) {
                    int c = 0, cs = 0;
                    for (int q = 0; q < N; q++) {
                        if (q == p) continue;
                        // copies of token q at positions q + k N with targets t[q] + k N
                        // later smaller: position q + kN > p and t[q] + kN < t[p]
                        // k ranges where both hold
                        for (int k = -3; k <= 3; k++) {
                            int pos = q + k * N, tg = t[q] + k * N;
                            if (pos > p && tg < t[p]) c++;
                            if (pos < p && tg > t[p]) cs++;
                        }
                    }
                    UJ += (3 - c % 3) % 3;
                    UK += (3 - cs % 3) % 3;
                }
                int IJ = (UJ & 1) ? UJ + 3 : UJ;
                int IK = (UK & 1) ? UK + 3 : UK;
                int w = (l - Lmin) + std::min(IJ, IK);
                if (w < best) best = w;
            }
            int E = X - Lmin; if (E > 79) E = 79; if (E < 0) E = 0;
            int W = 3 * d0 - Lmin;
            lr[E * 6 + 0]++;
            if (best < W) lr[E * 6 + 1]++; else if (best == W) lr[E * 6 + 2]++; else lr[E * 6 + 3]++;
            if (Lmin + best > 3 * D) { lr[E * 6 + 4]++; if (d0 >= D - 1) lr[E * 6 + 5]++; if (lb.size() < 200) lb.push_back((u64)r);
                #pragma omp critical
                { if (E <= 4) { printf("LOWE E=%d d=%d W=%d Wengine=%d rank=%llu", E, d0, W, best, (u64)r); for (int p = 0; p < N; p++) printf("%c%d", p ? 44 : 32, arr[p]); printf("\n"); } } }
            int g = best - W; if (g < -10) g = -10; if (g > 28) g = 28;
            lg[g + 10]++;
        }
        #pragma omp critical
        {
            for (int a = 0; a < 80; a++) for (int c = 0; c < 6; c++) res[a][c] += lr[a * 6 + c];
            for (int i = 0; i < 40; i++) gapHist[i] += lg[i];
            badr.insert(badr.end(), lb.begin(), lb.end());
        }
    }
    printf("N=%d X=%d D=%d maxExcess=%d stride=%lld\n", N, X, D, maxEx, stride);
    printf("  E    tested     under     exact      over     overD  overD&d>=D-1\n");
    u64 tot[6] = {0, 0, 0, 0, 0, 0};
    for (int a = 0; a < 80; a++) if (res[a][0]) {
        printf("%3d %9llu %9llu %9llu %9llu %9llu %9llu\n", a, res[a][0], res[a][1], res[a][2], res[a][3], res[a][4], res[a][5]);
        for (int c = 0; c < 6; c++) tot[c] += res[a][c];
    }
    printf("TOT %9llu %9llu %9llu %9llu %9llu %9llu\n", tot[0], tot[1], tot[2], tot[3], tot[4], tot[5]);
    printf("Wengine - W histogram:");
    for (int i = 0; i < 40; i++) if (gapHist[i]) printf(" %d:%llu", i - 10, gapHist[i]);
    printf("\n");
    std::sort(badr.begin(), badr.end());
    printf("first overD ranks:");
    for (size_t i = 0; i < badr.size() && i < 12; i++) printf(" %llu", badr[i]);
    printf("\n");
    return 0;
}
