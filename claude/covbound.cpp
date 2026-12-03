// Window-covering lower bound for the wrapped 4-cycle word metric (valid for every n).
//
// A move on the window (s, s+1, s+2, s+3) makes one adjacent swap at each of the cuts s, s+1, s+2.
// Let m_s be the number of moves of a word at window s and w the affine lift of the word.  The number of swaps
// at cut q is m_q + m_{q-1} + m_{q-2} >= phi_w(q) (rightward crossings of cut q in w).  Hence
//     (number of moves) >= C(phi_w) := min { sum m_s : m >= 0 integer, m_q + m_{q-1} + m_{q-2} >= phi_w(q) for all q }.
// Minimising over lifts (binary lifts suffice: removing a lap lowers phi pointwise) and using 3m >= L, parity:
//     d(x) >= LBcov(x) = parity-round( max( ceil(L/3), min_S C(phi_S) ) ).
// For 3 | n, summing the constraints over a residue class gives the class-flow bound, so LBcov >= that.
//
// Modes:
//   covbound exhaustive N dist.bin            all of S_N: validity and tightness
//   covbound dump N file.bin                  entries (rank | d<<56) from bfs3 topobs / layer dumps: how many have LBcov = d
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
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
static int cover(const int *phi, int n, int cap) {
    // min sum m_s with m_q + m_{q-1} + m_{q-2} >= phi[q] (indices mod n)
    int F = 0; for (int q = 0; q < n; q++) F = std::max(F, phi[q]);
    int best = 1 << 30; int m[40];
    for (int m0 = 0; m0 <= F; m0++) for (int m1 = 0; m1 <= F; m1++) {
        m[0] = m0; m[1] = m1; int tot = m0 + m1;
        for (int q = 2; q < n && tot < best; q++) { int need = phi[q] - m[q - 1] - m[q - 2]; m[q] = need > 0 ? need : 0; tot += m[q]; }
        if (tot >= best) continue;
        // wrap constraints at cuts 0 and 1: m0 + m[n-1] + m[n-2] >= phi[0];  m1 + m0 + m[n-1] >= phi[1]
        int extra = std::max(0, std::max(phi[1] - m1 - m0 - m[n - 1], phi[0] - m0 - m[n - 1] - m[n - 2]));
        tot += extra;
        if (tot < best) best = tot;
        if (best <= cap) return best;
    }
    return best;
}
static int lbcov(const int *arr, int *outL = nullptr, int *outC = nullptr) {
    int n = N; int e[32]; int K = 0, par = 0;
    for (int p = 0; p < n; p++) { int v = arr[p] - p; if (v < 0) { v += n; K++; } e[p] = v; }
    { bool seen[32] = {false}; int cyc = 0; for (int i = 0; i < n; i++) if (!seen[i]) { cyc++; int j = i; while (!seen[j]) { seen[j] = true; j = arr[j]; } } par = (n - cyc) & 1; }
    // minimal length
    int idx[32], d[32];
    for (int p = 0; p < n; p++) idx[p] = p;
    std::sort(idx, idx + n, [&](int x, int y) { return e[x] > e[y]; });
    for (int t = 0; t < n; t++) d[idx[t]] = (t < K) ? e[idx[t]] - n : e[idx[t]];
    int L = 0;
    for (int i = 0; i < n; i++) { int ti = i + d[i]; for (int j = i + 1; j < n; j++) { int tj = j + d[j]; L += (tj < ti) + (tj - n > ti); } }
    int lbL = (L + 2) / 3;
    int bestC = 1 << 30;
    if (K == 0) bestC = 0;
    else {
        // base profile: everybody right; then subtract the left movers
        int base[32]; memset(base, 0, sizeof(base));
        for (int p = 0; p < n; p++) for (int t = 0; t < e[p]; t++) base[(p + t) % n]++;
        unsigned long long S = (1ULL << K) - 1, lim = 1ULL << n;
        int phi[32];
        while (S < lim) {
            memcpy(phi, base, sizeof(int) * n);
            unsigned long long mm = S; int sum = 0;
            while (mm) { int i = __builtin_ctzll(mm); mm &= mm - 1; for (int t = 0; t < e[i]; t++) phi[(i + t) % n]--; }
            for (int q = 0; q < n; q++) sum += phi[q];
            if ((sum + 2) / 3 < bestC) {
                int c = cover(phi, n, lbL);
                if (c < bestC) bestC = c;
                if (bestC <= lbL) break;
            }
            unsigned long long c2 = S & (~S + 1), r = S + c2;
            S = (((r ^ S) >> 2) / c2) | r;
        }
    }
    int need = std::max(lbL, bestC);
    if ((need ^ par) & 1) need++;
    if (outL) *outL = L;
    if (outC) *outC = bestC;
    return need;
}
int main(int argc, char **argv) {
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    std::string mode = argv[1];
    N = atoi(argv[2]);
    if (mode == "covtest") {
        // compare the greedy cover() with an exact DP on random profiles
        int n = N; unsigned seed = 12345; long long trials = atoll(argv[3]); long long bad = 0;
        for (long long tr = 0; tr < trials; tr++) {
            int phi[40]; int F = 0;
            for (int q = 0; q < n; q++) { seed = seed * 1103515245u + 12345u; phi[q] = (seed >> 16) % 6; F = std::max(F, phi[q]); }
            int g = cover(phi, n, -1);
            // exact: enumerate m0, m1; DP over (m_{q-1}, m_q)
            int best = 1 << 30; int R = F + 1;
            for (int m0 = 0; m0 < R; m0++) for (int m1 = 0; m1 < R; m1++) {
                std::vector<int> dp(R * R, 1 << 30), nd(R * R);
                dp[m0 * R + m1] = m0 + m1;
                for (int q = 2; q < n; q++) {
                    std::fill(nd.begin(), nd.end(), 1 << 30);
                    for (int u = 0; u < R; u++) for (int v = 0; v < R; v++) { int cur = dp[u * R + v]; if (cur >= (1 << 30)) continue;
                        for (int t = std::max(0, phi[q] - u - v); t < R; t++) { int &x = nd[v * R + t]; if (cur + t < x) x = cur + t; } }
                    dp.swap(nd);
                }
                for (int u = 0; u < R; u++) for (int v = 0; v < R; v++) { int cur = dp[u * R + v]; if (cur >= (1 << 30)) continue;
                    // u = m_{n-2}, v = m_{n-1}
                    if (m0 + v + u >= phi[0] && m1 + m0 + v >= phi[1] && cur < best) best = cur; }
            }
            if (g != best) { bad++; if (bad <= 5) { printf("MISMATCH greedy=%d exact=%d phi=", g, best); for (int q = 0; q < n; q++) printf("%d ", phi[q]); printf("\n"); } }
        }
        printf("covtest n=%d trials=%lld mismatches=%lld\n", n, trials, bad);
        return 0;
    }
    if (mode == "one") {
        // covbound one N "p0,p1,..." : covering bound of a single permutation (any N <= 30)
        int arr[32]; std::string t = argv[3]; int i = 0; size_t pos = 0;
        while (pos < t.size() && i < N) { size_t q = t.find((char)44, pos); if (q == std::string::npos) q = t.size(); arr[i++] = atoi(t.substr(pos, q - pos).c_str()); pos = q + 1; }
        int L, C; int lb = lbcov(arr, &L, &C);
        printf("N=%d L=%d f(L)=%d  min over binary lifts of C(phi)=%d  LBcov=%d\n", N, L, (L + 2 * (L % 3)) / 3, C, lb);
        return 0;
    }
    if (mode == "exhaustive") {
        u64 total = FACT[N];
        std::vector<uint8_t> dist(total);
        FILE *f = fopen(argv[3], "rb"); if (fread(dist.data(), 1, total, f) != total) return 1; fclose(f);
        static u64 hist[64], histf[64]; u64 bad = 0; static u64 cnt_by_d[64], tight_by_d[64], tightf_by_d[64];
        #pragma omp parallel
        {
            u64 lh[64] = {0}, lhf[64] = {0}, lc[64] = {0}, lt[64] = {0}, ltf[64] = {0}; u64 lbad = 0;
            #pragma omp for schedule(dynamic, 2048)
            for (long long r = 0; r < (long long)total; r++) {
                int arr[16]; unrank((u64)r, arr);
                int L; int lb = lbcov(arr, &L);
                int d = dist[r]; int fl = (L + 2 * (L % 3)) / 3;
                if (lb > d) lbad++; else lh[d - lb]++;
                lhf[d - fl]++;
                lc[d]++; if (lb == d) lt[d]++; if (fl == d) ltf[d]++;
            }
            #pragma omp critical
            { for (int i = 0; i < 64; i++) { hist[i] += lh[i]; histf[i] += lhf[i]; cnt_by_d[i] += lc[i]; tight_by_d[i] += lt[i]; tightf_by_d[i] += ltf[i]; } bad += lbad; }
        }
        printf("N=%d: violations (LBcov > d) = %llu\n", N, bad);
        for (int i = 0; i < 64; i++) if (hist[i] || histf[i]) printf("   gap %d:  d - LBcov: %llu    d - f(L): %llu\n", i, hist[i], histf[i]);
        for (int i = 0; i < 64; i++) if (cnt_by_d[i]) printf("   d=%d: %llu perms, LBcov tight %llu, f(L) tight %llu\n", i, cnt_by_d[i], tight_by_d[i], tightf_by_d[i]);
        return 0;
    }
    if (mode == "dump") {
        FILE *f = fopen(argv[3], "rb"); if (!f) return 1;
        std::vector<u64> buf; { u64 v; while (fread(&v, 8, 1, f) == 1) buf.push_back(v); } fclose(f);
        long long maxitems = (argc > 4) ? atoll(argv[4]) : (long long)buf.size();
        if ((long long)buf.size() > maxitems) buf.resize(maxitems);
        int haveD = (argc > 5) ? atoi(argv[5]) : -1;   // if >= 0: all entries have this distance (layer dump)
        static u64 tight[64], total_[64], tightf[64]; u64 bad = 0;
        #pragma omp parallel for schedule(dynamic, 16)
        for (long long i = 0; i < (long long)buf.size(); i++) {
            u64 v = buf[i]; u64 r = v & ((1ULL << 56) - 1); int d = (haveD >= 0) ? haveD : (int)(v >> 56);
            int arr[16]; unrank(r, arr);
            int L; int lb = lbcov(arr, &L);
            int fl = (L + 2 * (L % 3)) / 3;
            #pragma omp critical
            { total_[d]++; if (lb == d) tight[d]++; if (fl == d) tightf[d]++; if (lb > d) bad++; }
        }
        printf("N=%d dump %s: entries=%zu violations=%llu\n", N, argv[3], buf.size(), bad);
        for (int d = 0; d < 64; d++) if (total_[d]) printf("   d=%d: %llu entries; f(L) = d for %llu; LBcov = d for %llu\n", d, total_[d], tightf[d], tight[d]);
        return 0;
    }
    return 2;
}
