// Linear (non-wrapping) consecutive 4-cycle BFS on S_n, and the radius of the "band" sets
//   Band(a,b) = { pi in S_n : pi(i)-i <= b and i-pi(i) <= a for all i },  a+b = n
// ( = lower Bruhat interval of the block exchange a|b ).
// Prints, for each b, max d_lin over Band(n-b,b), the bound floor((ab+4)/3), and an argmax.
// Also the histogram over (b, e = ab - inv, d).
// Usage: lin_band N [wrap(0/1)]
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
static inline u64 rankp(const int *arr) {
    u64 r = 0; unsigned used = 0;
    for (int i = 0; i < N; i++) {
        int v = arr[i];
        int c = v - __builtin_popcount(used & ((1u << v) - 1));
        r += (u64)c * FACT[N - 1 - i];
        used |= 1u << v;
    }
    return r;
}
int main(int argc, char **argv) {
    N = atoi(argv[1]);
    int wrap = (argc > 2) ? atoi(argv[2]) : 0;
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    u64 total = FACT[N];
    std::vector<uint8_t> dist(total, 255);
    dist[0] = 0;
    int depth = 0;
    int nwin = wrap ? N : N - 3;
    while (true) {
        u64 added = 0;
        #pragma omp parallel for schedule(dynamic, 65536) reduction(+:added)
        for (long long r = 0; r < (long long)total; r++) {
            if (dist[r] != depth) continue;
            int arr[16], b[16];
            unrank((u64)r, arr);
            for (int s = 0; s < nwin; s++) {
                int p0 = s, p1 = (s + 1) % N, p2 = (s + 2) % N, p3 = (s + 3) % N;
                memcpy(b, arr, sizeof(int) * N);
                b[p0] = arr[p1]; b[p1] = arr[p2]; b[p2] = arr[p3]; b[p3] = arr[p0];
                u64 q = rankp(b);
                if (dist[q] == 255) { dist[q] = depth + 1; added++; }
                b[p0] = arr[p3]; b[p1] = arr[p0]; b[p2] = arr[p1]; b[p3] = arr[p2];
                q = rankp(b);
                if (dist[q] == 255) { dist[q] = depth + 1; added++; }
            }
        }
        if (!added) break;
        depth++;
    }
    printf("N=%d wrap=%d diameter=%d\n", N, wrap, depth);
    static int maxd[20]; static u64 arg[20]; static u64 cnt[20];
    static u64 hist[20][140][40];
    for (int b = 0; b < 20; b++) maxd[b] = -1;
    #pragma omp parallel
    {
        int lmax[20]; u64 larg[20], lcnt[20];
        std::vector<u64> lh(20 * 140 * 40, 0);
        for (int b = 0; b < 20; b++) { lmax[b] = -1; larg[b] = 0; lcnt[b] = 0; }
        #pragma omp for schedule(dynamic, 65536)
        for (long long r = 0; r < (long long)total; r++) {
            int arr[16];
            unrank((u64)r, arr);
            int mR = 0, mL = 0, inv = 0;
            for (int i = 0; i < N; i++) {
                // arr[pos] = token (home); token at pos i moves to arr[i]: right-displacement arr[i]-i
                mR = std::max(mR, arr[i] - i); mL = std::max(mL, i - arr[i]);
                for (int j = i + 1; j < N; j++) inv += (arr[j] < arr[i]);
            }
            if (mR + mL > N) continue;
            int dd = dist[r];
            for (int b = mR; b <= N - mL; b++) {
                int a = N - b; int e = a * b - inv;
                lcnt[b]++;
                if (dd > lmax[b]) { lmax[b] = dd; larg[b] = r; }
                if (e >= 0 && e < 140 && dd < 40) lh[(b * 140 + e) * 40 + dd]++;
            }
        }
        #pragma omp critical
        for (int b = 0; b < 20; b++) {
            cnt[b] += lcnt[b];
            if (lmax[b] > maxd[b]) { maxd[b] = lmax[b]; arg[b] = larg[b]; }
            for (int e = 0; e < 140; e++) for (int d = 0; d < 40; d++) hist[b][e][d] += lh[(b * 140 + e) * 40 + d];
        }
    }
    printf("  b   a   ab  floor((ab+4)/3)  count   maxd   argmax\n");
    for (int b = 0; b <= N; b++) {
        int a = N - b; int arr[16]; unrank(arg[b], arr);
        printf("%3d %3d %4d %6d %12llu %5d %s  [", b, a, a * b, (a * b + 4) / 3, cnt[b], maxd[b], maxd[b] <= (a * b + 4) / 3 ? "ok " : "NO ");
        for (int i = 0; i < N; i++) printf("%d%s", arr[i], i + 1 < N ? "," : "");
        printf("]\n");
    }
    printf("per (b,e): max d / count at max, for small e\n");
    for (int b = 3; b <= N - 3; b++) {
        int a = N - b;
        printf("b=%d ab=%d:", b, a * b);
        for (int e = 0; e <= 16; e++) {
            int md = -1; for (int d = 0; d < 40; d++) if (hist[b][e][d]) md = d;
            if (md >= 0) { int L = a * b - e; int wmin = 2 * (L % 3); printf(" e%d:d%d(k%d,%llu)", e, md, (3 * md - L - wmin) / 6, hist[b][e][md]); }
        }
        printf("\n");
    }
    return 0;
}
