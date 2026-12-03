// "Bruhat domination" test on exhaustive data.
// For x in Adm(n-b, b) with e = ab - L(x) >= 2 bumps: an up-cover is y = x*(i j) with L(y) = L(x)+1 and b still
// admissible for y.  x is 2-dominated if some two-step ancestor z (up-cover of an up-cover) has d(z) >= d(x).
// If every x with e >= 2 is 2-dominated then max d over Adm(a,b) is attained at e in {0,1}.
// Usage: bruhat_dom N dist.bin b [emax]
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
    for (int i = 0; i < N; i++) { int v = arr[i]; int c = v - __builtin_popcount(used & ((1u << v) - 1)); r += (u64)c * FACT[N - 1 - i]; used |= 1u << v; }
    return r;
}
// minimal length and admissible interval
static inline int Linfo(const int *arr, int &blo, int &bhi) {
    int e[16], d[16], idx[16]; int k = 0;
    for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; k++; } e[p] = v; idx[p] = p; }
    std::sort(idx, idx + N, [&](int x, int y) { return e[x] > e[y]; });
    for (int t = 0; t < N; t++) d[idx[t]] = (t < k) ? e[idx[t]] - N : e[idx[t]];
    bhi = (k >= 1) ? e[idx[k - 1]] : N; blo = (k < N) ? e[idx[k]] : 0;
    int L = 0;
    for (int i = 0; i < N; i++) { int ti = i + d[i]; for (int j = i + 1; j < N; j++) { int tj = j + d[j]; L += (tj < ti) + (tj - N > ti); } }
    return L;
}
int main(int argc, char **argv) {
    N = atoi(argv[1]);
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    u64 total = FACT[N];
    std::vector<uint8_t> dist(total);
    FILE *f = fopen(argv[2], "rb"); if (fread(dist.data(), 1, total, f) != total) return 1; fclose(f);
    int b = atoi(argv[3]); int emax = (argc > 4) ? atoi(argv[4]) : 1000;
    int a = N - b, ab = a * b;
    static u64 cnt[200], dom1[200], dom2[200], fail[200];
    u64 exfail[200]; memset(exfail, 0xff, sizeof(exfail));
    #pragma omp parallel
    {
        u64 lc[200] = {0}, l1[200] = {0}, l2[200] = {0}, lf[200] = {0}; u64 lex[200]; memset(lex, 0xff, sizeof(lex));
        #pragma omp for schedule(dynamic, 16384)
        for (long long r = 0; r < (long long)total; r++) {
            int x[16], y[16], z[16]; unrank((u64)r, x);
            int blo, bhi; int L = Linfo(x, blo, bhi);
            if (b < blo || b > bhi) continue;
            int e = ab - L; if (e < 2 || e > emax || e >= 200) continue;
            int dx = dist[r];
            lc[e]++;
            bool ok1 = false, ok2 = false;
            // level one
            std::vector<u64> ups;
            for (int i = 0; i < N && !ok1; i++) for (int j = i + 1; j < N; j++) {
                memcpy(y, x, sizeof(int) * N); std::swap(y[i], y[j]);
                int lo, hi; int Ly = Linfo(y, lo, hi);
                if (Ly != L + 1 || b < lo || b > hi) continue;
                u64 ry = rankp(y);
                if (dist[ry] == dx + 1) { ok1 = true; break; }
                ups.push_back(ry);
            }
            if (ok1) { l1[e]++; continue; }
            for (size_t t = 0; t < ups.size() && !ok2; t++) {
                unrank(ups[t], y);
                for (int i = 0; i < N && !ok2; i++) for (int j = i + 1; j < N; j++) {
                    memcpy(z, y, sizeof(int) * N); std::swap(z[i], z[j]);
                    int lo, hi; int Lz = Linfo(z, lo, hi);
                    if (Lz != L + 2 || b < lo || b > hi) continue;
                    if (dist[rankp(z)] >= dx) { ok2 = true; break; }
                }
            }
            if (ok2) l2[e]++; else { lf[e]++; if (lex[e] == ~0ULL) lex[e] = (u64)r; }
        }
        #pragma omp critical
        for (int e = 0; e < 200; e++) { cnt[e] += lc[e]; dom1[e] += l1[e]; dom2[e] += l2[e]; fail[e] += lf[e]; if (exfail[e] == ~0ULL && lex[e] != ~0ULL) exfail[e] = lex[e]; }
    }
    printf("N=%d grid (%d,%d): e : count  up-cover with d+1  two-step ancestor with d>=d(x)  NOT dominated [example]\n", N, a, b);
    for (int e = 2; e < 200; e++) if (cnt[e]) {
        printf("  e=%2d: %12llu %12llu %12llu %10llu", e, cnt[e], dom1[e], dom2[e], fail[e]);
        if (fail[e]) { int x[16]; unrank(exfail[e], x); printf("   ["); for (int i = 0; i < N; i++) printf("%d%s", x[i], i + 1 < N ? "," : ""); printf("] d=%d", dist[exfail[e]]); }
        printf("\n");
    }
    return 0;
}
