// Test of a two-token reduction.
// For x in S_n and a cyclic position p with arr[p+1] = arr[p] + eps (mod n), eps = +1 ("rising pair") or -1
// ("falling pair"), delete the two positions and the two values and relabel cyclically.  The deleted pair has
// to travel Delta = (v - p) mod n positions (v = smaller value, cyclically); with h = Delta or Delta - n the
// reduced permutation is y_h[i] = (xbar0[i] + h) mod (n-2).
// Tabulates T = d_n(x) - min_h d_{n-2}(y_h) for all (x, p), per eps, and per distance-from-top D - d_n(x).
// usage: pair_removal N distN.bin distN-2.bin
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>
typedef unsigned long long u64;
static u64 FACT[21];
static inline void unrank(int N, u64 r, int *arr) {
    u64 avail = 0xFEDCBA9876543210ULL;
    for (int i = 0; i < N; i++) {
        u64 f = FACT[N - 1 - i];
        int d = (int)(r / f); r -= (u64)d * f;
        arr[i] = (int)((avail >> (4 * d)) & 15);
        u64 low = (d == 0) ? 0 : ((1ULL << (4 * d)) - 1);
        avail = (avail & low) | ((avail >> 4) & ~low);
    }
}
static inline u64 rank_of(int N, const int *arr) {
    u64 r = 0; int used = 0;
    for (int i = 0; i < N; i++) {
        int v = arr[i];
        int smaller = v - __builtin_popcount(used & ((1 << v) - 1));
        r += (u64)smaller * FACT[N - 1 - i];
        used |= 1 << v;
    }
    return r;
}
int main(int argc, char **argv) {
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    int N = atoi(argv[1]); int M = N - 2;
    u64 total = FACT[N], totalM = FACT[M];
    std::vector<uint8_t> dist(total), distM(totalM);
    FILE *f = fopen(argv[2], "rb"); if (!f || fread(dist.data(), 1, total, f) != total) { printf("cannot read table N\n"); return 1; } fclose(f);
    f = fopen(argv[3], "rb"); if (!f || fread(distM.data(), 1, totalM, f) != totalM) { printf("cannot read table N-2\n"); return 1; } fclose(f);
    int X = N * N / 4, D = (X + 4) / 3, XM = M * M / 4, DM = (XM + 4) / 3;
    int maxdM = 0; for (u64 i = 0; i < totalM; i++) if (distM[i] > maxdM) maxdM = distM[i];
    // hist[eps][topdist(0..3)][T + 8]
    static u64 hist[2][4][40];
    static u64 nx[4], nxpair[4], nxgood[4];   // per topdist: elements, elements with a pair, elements with a pair achieving T <= D - DM
    #pragma omp parallel
    {
        std::vector<u64> lh(2 * 4 * 40, 0), lnx(4, 0), lnp(4, 0), lng(4, 0);
        #pragma omp for schedule(dynamic, 4096)
        for (long long r = 0; r < (long long)total; r++) {
            int arr[16]; unrank(N, (u64)r, arr);
            int d = dist[r];
            int td = D - d; if (td > 3) td = 3; if (td < 0) td = 0;
            lnx[td]++;
            bool anyp = false, good = false;
            for (int p = 0; p < N; p++) {
                int a0 = arr[p], a1 = arr[(p + 1) % N];
                int eps;
                if ((a0 + 1) % N == a1) eps = 0; else if ((a1 + 1) % N == a0) eps = 1; else continue;
                int v = (eps == 0) ? a0 : a1;
                int xb[16];
                for (int i = 0; i < M; i++) xb[i] = ((arr[(p + 2 + i) % N] - (v + 2)) % N + N) % N;
                int Delta = ((v - p) % N + N) % N;
                int best = 1000;
                for (int c = 0; c < 2; c++) {
                    int h = (c == 0) ? Delta : Delta - N;
                    int y[16];
                    for (int i = 0; i < M; i++) y[i] = ((xb[i] + h) % M + M) % M;
                    int dd = distM[rank_of(M, y)];
                    if (dd < best) best = dd;
                }
                int T = d - best;
                int ti = T + 8; if (ti < 0) ti = 0; if (ti > 39) ti = 39;
                lh[(eps * 4 + td) * 40 + ti]++;
                anyp = true;
                if (T <= D - DM) good = true;
            }
            if (anyp) lnp[td]++;
            if (good) lng[td]++;
        }
        #pragma omp critical
        {
            for (int e = 0; e < 2; e++) for (int t = 0; t < 4; t++) for (int i = 0; i < 40; i++) hist[e][t][i] += lh[(e * 4 + t) * 40 + i];
            for (int t = 0; t < 4; t++) { nx[t] += lnx[t]; nxpair[t] += lnp[t]; nxgood[t] += lng[t]; }
        }
    }
    printf("N=%d D=%d   N-2=%d Dformula=%d actual max d=%d   allowed step D(N)-D(N-2) = %d\n", N, D, M, DM, maxdM, D - DM);
    for (int e = 0; e < 2; e++) for (int t = 0; t < 4; t++) {
        printf("%s pair, D - d(x) %s %d:  T histogram:", e == 0 ? "rising " : "falling", t == 3 ? ">=" : "=", t);
        for (int i = 0; i < 40; i++) if (hist[e][t][i]) printf(" %d:%llu", i - 8, hist[e][t][i]);
        printf("\n");
    }
    for (int t = 0; t < 4; t++) printf("D - d %s %d: elements %llu, with some pair %llu, with a pair giving T <= step %llu\n", t == 3 ? ">=" : "=", t, nx[t], nxpair[t], nxgood[t]);
    return 0;
}
