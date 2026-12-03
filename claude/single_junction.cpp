// Elements below ONE lift of the rotation in affine Bruhat order ("single-junction" when the lift is contiguous).
// usage: single_junction N dist.bin b runs
//   runs = 1: contiguous lift (R^a L^b);  runs = m: the L positions are split into m equal arcs when possible
//          (pattern: m blocks of  R^(a/m) L^(b/m))
// Enumerates the Bruhat lower interval of that lift by repeated covers w -> w t (affine transposition, length
// drops by exactly 1), projects to S_N, looks up the exact distance, and tabulates the waste W = 3d - l by
// e = ab - l.  Reports the maximum d and the distribution of (W - Wmin)/6.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <unordered_set>
typedef unsigned long long u64;
static int N;
static u64 FACT[21];
static u64 rank_of(const int *arr) {
    u64 r = 0; int used = 0;
    for (int i = 0; i < N; i++) {
        int v = arr[i];
        int smaller = v - __builtin_popcount(used & ((1 << v) - 1));
        r += (u64)smaller * FACT[N - 1 - i];
        used |= 1 << v;
    }
    return r;
}
static int afflen(const int *t) {
    int L = 0;
    for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
        int D = t[i] - t[j];
        if (D > 0) L += (D - 1) / N + 1; else if (D < 0) L += (-D - 1) / N;
    }
    return L;
}
static u64 pack(const int *t) {   // displacements in [-N, N] -> 5 bits each (N <= 12)
    u64 k = 0;
    for (int i = 0; i < N; i++) k = k * 32 + (u64)(t[i] - i + 16);
    return k;
}
static void unpack(u64 k, int *t) {
    for (int i = N - 1; i >= 0; i--) { t[i] = (int)(k % 32) - 16 + i; k /= 32; }
}
int main(int argc, char **argv) {
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    N = atoi(argv[1]);
    u64 total = FACT[N];
    std::vector<uint8_t> dist(total);
    FILE *f = fopen(argv[2], "rb"); if (!f || fread(dist.data(), 1, total, f) != total) { printf("cannot read table\n"); return 1; } fclose(f);
    int b = atoi(argv[3]), a = N - b; int runs = (argc > 4) ? atoi(argv[4]) : 1;
    int t0[16];
    {   // type pattern: runs blocks of R^(a/runs) L^(b/runs) (remainders go to the first block)
        int pos = 0;
        for (int g = 0; g < runs; g++) {
            int ra = a / runs + (g < a % runs ? 1 : 0), lb = b / runs + (g < b % runs ? 1 : 0);
            for (int i = 0; i < ra; i++) { t0[pos] = pos + b; pos++; }
            for (int i = 0; i < lb; i++) { t0[pos] = pos - a; pos++; }
        }
    }
    int l0 = afflen(t0);
    printf("N=%d grid (%d,%d) runs=%d  lift length %d\n", N, a, b, runs, l0);
    std::vector<std::vector<u64> > lev(l0 + 1);
    std::unordered_set<u64> seen;
    lev[l0].push_back(pack(t0)); seen.insert(pack(t0));
    std::unordered_set<u64> physSeen;
    static u64 hist[64][8];
    int maxd = 0; u64 nphys = 0;
    int M3 = a * b;
    for (int l = l0; l >= 1; l--) {
        for (size_t idx = 0; idx < lev[l].size(); idx++) {
            int t[16]; unpack(lev[l][idx], t);
            // physical projection and statistics
            int arr[16]; for (int i = 0; i < N; i++) arr[i] = ((t[i] % N) + N) % N;
            u64 r = rank_of(arr);
            if (physSeen.insert(r).second) {
                int d = dist[r]; int e = M3 - l; int W = 3 * d - l; int Wmin = 2 * (l % 3);
                int k = (W - Wmin) / 6; if (k > 7) k = 7; if (k < 0) k = 0;
                if (e < 64) hist[e][k]++;
                if (d > maxd) maxd = d;
                nphys++;
            }
            // covers: swap values at positions i and j + kN (i < j + kN), k in {-1,0,1}
            for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) for (int k = -1; k <= 1; k++) {
                if (j == i) continue;
                int pj = j + k * N; if (pj <= i) continue;
                int vi = t[i], vj = t[j] + k * N;
                if (vi < vj) continue;                       // must be an inversion to go down
                int s[16]; memcpy(s, t, sizeof(int) * N);
                s[i] = vj; s[j] = vi - k * N;
                if (afflen(s) != l - 1) continue;
                u64 key = pack(s);
                if (seen.insert(key).second) lev[l - 1].push_back(key);
            }
        }
        if (seen.size() > 60000000ULL) { printf("stopping at length %d: too many elements\n", l); break; }
    }
    printf("affine elements below the lift: %llu, distinct permutations: %llu, max d = %d (ab/3 = %.2f)\n", (u64)seen.size(), nphys, maxd, M3 / 3.0);
    printf("  e    k=0      k=1      k=2      k=3+\n");
    for (int e = 0; e < 64; e++) if (hist[e][0] + hist[e][1] + hist[e][2] + hist[e][3] + hist[e][4]) {
        u64 k3 = 0; for (int k = 3; k < 8; k++) k3 += hist[e][k];
        printf("%3d %8llu %8llu %8llu %8llu\n", e, hist[e][0], hist[e][1], hist[e][2], k3);
    }
    return 0;
}
