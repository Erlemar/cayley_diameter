// Cut-class lower bound against the exact distance table (3 | n).
// A move swaps at three consecutive cuts, one in each residue class mod 3 when 3 | n, so every class of cuts gets
// exactly d swaps.  For a lift w the right-movers must cross Phi_k(w) cuts of class k, hence d >= Phi_k(w), and
// d >= Lambda(w)/3.  LB(x) = min over binary lifts of max(ceil(Lambda/3), Phi_0, Phi_1, Phi_2), then raised to the
// parity of x.  Prints the histogram of d - LB' and a few worst examples.
// usage: cutclass_lb n distfile mode [count] [seed]     mode 0: all permutations, 1: random sample of `count`,
//                                                         2: all permutations with d >= count
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <algorithm>
typedef unsigned long long u64;
static int n;
static u64 fact[21];
static void unrank(u64 r, int *arr) {
    int items[20]; for (int i = 0; i < n; i++) items[i] = i;
    int m = n;
    for (int i = 0; i < n; i++) { u64 f = fact[n - 1 - i]; int q = (int)(r / f); r %= f; arr[i] = items[q]; for (int j = q; j < m - 1; j++) items[j] = items[j + 1]; m--; }
}
static u64 rng_state = 88172645463325252ULL;
static u64 rnd() { rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17; return rng_state; }
// returns LB (before parity) and fills best stats
static int lower_bound(const int *arr, int *bestL, int *bestPhi) {
    int e[20]; int tot = 0;
    for (int p = 0; p < n; p++) { e[p] = ((arr[p] - p) % n + n) % n; tot += e[p]; }
    int K = tot / n;
    int best = 1 << 30;
    // enumerate subsets of size K
    std::vector<int> comb(K); for (int i = 0; i < K; i++) comb[i] = i;
    while (true) {
        int d[20]; for (int p = 0; p < n; p++) d[p] = e[p];
        for (int i = 0; i < K; i++) d[comb[i]] -= n;
        // inversions per period
        int L = 0;
        for (int i = 0; i < n; i++) { int ti = i + d[i]; for (int j = i + 1; j < n; j++) { int tj = j + d[j]; L += (tj < ti) + (tj - n > ti) + (tj + n < ti) ; } }
        int phi[3] = {0, 0, 0};
        for (int p = 0; p < n; p++) if (d[p] > 0) for (int q = p; q < p + d[p]; q++) phi[q % 3]++;
        int v = (L + 2) / 3; for (int k = 0; k < 3; k++) if (phi[k] > v) v = phi[k];
        if (v < best) { best = v; *bestL = L; bestPhi[0] = phi[0]; bestPhi[1] = phi[1]; bestPhi[2] = phi[2]; }
        int i = K - 1; while (i >= 0 && comb[i] == n - K + i) i--;
        if (i < 0) break;
        comb[i]++; for (int j = i + 1; j < K; j++) comb[j] = comb[j - 1] + 1;
    }
    return best;
}
static int sign_parity(const int *arr) { int c = 0; for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) c += arr[i] > arr[j]; return c & 1; }
int main(int argc, char **argv) {
    n = atoi(argv[1]); const char *path = argv[2]; int mode = atoi(argv[3]);
    long long count = argc > 4 ? atoll(argv[4]) : 0; if (argc > 5) rng_state ^= (u64)atoll(argv[5]) * 0x9E3779B97F4A7C15ULL;
    fact[0] = 1; for (int i = 1; i <= 20; i++) fact[i] = fact[i - 1] * i;
    u64 total = fact[n];
    FILE *f = fopen(path, "rb"); if (!f) { printf("cannot open\n"); return 1; }
    std::vector<unsigned char> dist(total); if (fread(dist.data(), 1, total, f) != total) { printf("short read\n"); return 1; } fclose(f);
    std::map<int, long long> hist; std::map<std::pair<int,int>, long long> hist2;   // (d, diff)
    int shown = 0; long long done = 0;
    u64 iters = (mode == 1) ? (u64)count : total;
    for (u64 it = 0; it < iters; it++) {
        u64 r = (mode == 1) ? rnd() % total : it;
        int dd = dist[r];
        if (mode == 2 && dd < count) continue;
        int arr[20]; unrank(r, arr);
        int bl = 0, bp[3] = {0,0,0};
        int lb = lower_bound(arr, &bl, bp);
        if ((lb & 1) != sign_parity(arr)) lb++;
        int diff = dd - lb;
        hist[diff]++; hist2[std::make_pair(dd, diff)]++; done++;
        if ((diff < 0 || diff >= 2) && shown < 12) {
            shown++; printf("  d=%d LB=%d  lift L=%d phi=%d,%d,%d  arr=", dd, lb, bl, bp[0], bp[1], bp[2]);
            for (int i = 0; i < n; i++) printf("%d%s", arr[i], i + 1 < n ? "," : "\n");
        }
    }
    printf("n=%d elements=%lld\n", n, done);
    for (auto &kv : hist) printf("  d - LB' = %d : %lld\n", kv.first, kv.second);
    printf("by distance:\n");
    for (auto &kv : hist2) printf("  d=%d diff=%d : %lld\n", kv.first.first, kv.first.second, kv.second);
    return 0;
}
