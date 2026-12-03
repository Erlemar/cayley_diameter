// Falsification campaign for the diameter conjecture at n divisible by 3.
//
// For random near-rotation permutations x with class-flow lower bound LB(x) >= D(n)-1 the conjecture forces
// d(x) = LB(x) (parity).  We run an exact bounded DFS (admissible heuristic = class-flow bound, memo of
// exhausted states) with threshold T = LB(x).  Outcomes: FOUND (word replayed), EXHAUSTED (no word of length
// <= LB: this would DISPROVE the conjecture when LB >= D-1 ... see note), LIMIT (node budget hit).
//   Note: EXHAUSTED at T = LB means d >= LB + 2.  If LB = D-1 or D this exceeds D.
//
// Modes:
//   campaign selftest 12 dist_n12.bin samples seed      : compare the solver with the exact table
//   campaign run N samples seed maxnodes [minLB]         : the campaign
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <random>
#include <unordered_map>
#include <omp.h>
typedef unsigned long long u64;
static int N;
static u64 FACT[21];

static int Lmin_of(const int *arr) {
    int e[32], d[32], idx[32]; int k = 0;
    for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; k++; } e[p] = v; idx[p] = p; }
    std::sort(idx, idx + N, [&](int x, int y) { return e[x] > e[y]; });
    for (int t = 0; t < N; t++) d[idx[t]] = (t < k) ? e[idx[t]] - N : e[idx[t]];
    int L = 0;
    for (int i = 0; i < N; i++) { int ti = i + d[i]; for (int j = i + 1; j < N; j++) { int tj = j + d[j]; L += (tj < ti) + (tj - N > ti); } }
    return L;
}
static int lb_classflow(const int *arr) {
    int n = N;
    int e[32], rc[32][3];
    int K = 0, par = 0;
    for (int p = 0; p < n; p++) { int v = arr[p] - p; if (v < 0) { v += n; K++; } e[p] = v; }
    { bool seen[32] = {false}; int cyc = 0; for (int i = 0; i < n; i++) if (!seen[i]) { cyc++; int j = i; while (!seen[j]) { seen[j] = true; j = arr[j]; } } par = (n - cyc) & 1; }
    if (K == 0) return 0;
    int tot[3] = {0, 0, 0};
    for (int p = 0; p < n; p++) {
        int t = e[p] / 3, eps = e[p] % 3;
        for (int k = 0; k < 3; k++) rc[p][k] = t;
        if (eps >= 1) rc[p][p % 3]++;
        if (eps == 2) rc[p][(p + 1) % 3]++;
        for (int k = 0; k < 3; k++) tot[k] += rc[p][k];
    }
    int best = 1 << 30;
    unsigned long long S = (1ULL << K) - 1, lim = 1ULL << n;
    while (S < lim) {
        int ph0 = tot[0], ph1 = tot[1], ph2 = tot[2];
        unsigned long long m = S;
        while (m) { int i = __builtin_ctzll(m); m &= m - 1; ph0 -= rc[i][0]; ph1 -= rc[i][1]; ph2 -= rc[i][2]; }
        int mx = std::max(ph0, std::max(ph1, ph2));
        int m1 = mx + (((mx ^ par) & 1) ? 1 : 0);
        if (m1 < best) {
            int d[32];
            for (int i = 0; i < n; i++) d[i] = ((S >> i) & 1) ? e[i] - n : e[i];
            int L = 0;
            for (int i = 0; i < n; i++) { int ti = i + d[i]; for (int j = i + 1; j < n; j++) {
                int tj = j + d[j];
                for (int k = -2; k <= 2; k++) { long long a = i - (j + k * n), b = ti - (tj + k * n); if (a * b < 0) L++; }
            } }
            int need = std::max(mx, (L + 2) / 3);
            if ((need ^ par) & 1) need++;
            if (need < best) best = need;
        }
        unsigned long long c = S & (~S + 1), r = S + c;
        S = (((r ^ S) >> 2) / c) | r;
    }
    return best;
}
struct Key { u64 a, b; bool operator==(const Key &o) const { return a == o.a && b == o.b; } };
struct KeyHash { size_t operator()(const Key &k) const { return (size_t)(k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C15ULL) * 0xC2B2AE3D27D4EB4FULL); } };
static inline Key pack(const int *arr) {
    Key k{0, 0};
    for (int i = 0; i < N; i++) { if (i < 12) k.a |= (u64)arr[i] << (5 * i); else k.b |= (u64)arr[i] << (5 * (i - 12)); }
    return k;
}
struct Search {
    std::unordered_map<Key, int, KeyHash> failed;
    std::vector<int> path;
    long long nodes = 0, maxnodes = 0;
    bool limit_hit = false;
    static void apply(const int *arr, int mv, int *b) {
        int s = mv / 2, dir = mv % 2;
        int p0 = s, p1 = (s + 1) % N, p2 = (s + 2) % N, p3 = (s + 3) % N;
        memcpy(b, arr, sizeof(int) * N);
        if (dir == 0) { b[p0] = arr[p1]; b[p1] = arr[p2]; b[p2] = arr[p3]; b[p3] = arr[p0]; }
        else          { b[p0] = arr[p3]; b[p1] = arr[p0]; b[p2] = arr[p1]; b[p3] = arr[p2]; }
    }
    bool dfs(const int *arr, int rem) {
        bool isid = true;
        for (int i = 0; i < N; i++) if (arr[i] != i) { isid = false; break; }
        if (isid) return true;
        if (rem <= 0) return false;
        if (++nodes > maxnodes) { limit_hit = true; return false; }
        Key key = pack(arr);
        auto it = failed.find(key);
        if (it != failed.end() && it->second >= rem) return false;
        struct Ch { int h, L, mv; };
        Ch ch[64]; int nc = 0;
        int b[32];
        for (int mv = 0; mv < 2 * N; mv++) {
            apply(arr, mv, b);
            int L = Lmin_of(b);
            int fl = (L + 2 * (L % 3)) / 3;
            if (fl > rem - 1) continue;
            Key kc = pack(b);
            auto itc = failed.find(kc);
            if (itc != failed.end() && itc->second >= rem - 1) continue;
            int h = lb_classflow(b);
            if (h > rem - 1) continue;
            ch[nc++] = {h, L, mv};
        }
        std::sort(ch, ch + nc, [](const Ch &x, const Ch &y) { if (x.h != y.h) return x.h < y.h; return x.L < y.L; });
        for (int c = 0; c < nc; c++) {
            apply(arr, ch[c].mv, b);
            path.push_back(ch[c].mv);
            int bb[32]; memcpy(bb, b, sizeof(int) * N);
            if (dfs(bb, rem - 1)) return true;
            path.pop_back();
            if (limit_hit) return false;
        }
        int &f = failed[key];
        if (f < rem) f = rem;
        return false;
    }
    // returns 1 found, 0 exhausted, -1 limit
    int run(const int *arr, int T, long long mx) {
        failed.clear(); path.clear(); nodes = 0; maxnodes = mx; limit_hit = false;
        bool ok = dfs(arr, T);
        if (ok) {
            int a[32], b[32]; memcpy(a, arr, sizeof(int) * N);
            for (int mv : path) { apply(a, mv, b); memcpy(a, b, sizeof(int) * N); }
            for (int i = 0; i < N; i++) if (a[i] != i) { fprintf(stderr, "REPLAY FAILED\n"); return -2; }
            return 1;
        }
        return limit_hit ? -1 : 0;
    }
};
static u64 rankp(const int *arr) {
    u64 r = 0; unsigned used = 0;
    for (int i = 0; i < N; i++) { int v = arr[i]; int c = v - __builtin_popcount(used & ((1u << v) - 1)); r += (u64)c * FACT[N - 1 - i]; used |= 1u << v; }
    return r;
}
static void print_perm(const int *arr) { printf("["); for (int i = 0; i < N; i++) printf("%d%s", arr[i], i + 1 < N ? "," : ""); printf("]"); }

// random near-rotation: rho_b composed with a few local defects, and/or a short random walk
static void gen(std::mt19937 &rng, int *arr) {
    int half = N / 2;
    int b = half + (int)(rng() % 3) - 1;            // offsets half-1, half, half+1
    if (rng() % 4) b = half;
    int sig[32];
    for (int i = 0; i < N; i++) sig[i] = i;
    int mode = rng() % 3;
    if (mode != 1) {
        int nd = 1 + rng() % (N / 2);
        for (int t = 0; t < nd; t++) {
            int p = rng() % N; int kind = rng() % 6;
            int q1 = (p + 1) % N, q2 = (p + 2) % N, q3 = (p + 3) % N;
            if (kind == 0 || kind == 1) std::swap(sig[p], sig[q1]);
            else if (kind == 2) std::swap(sig[p], sig[q2]);
            else if (kind == 3) { int t0 = sig[p]; sig[p] = sig[q1]; sig[q1] = sig[q2]; sig[q2] = t0; }
            else if (kind == 4) { int t0 = sig[q2]; sig[q2] = sig[q1]; sig[q1] = sig[p]; sig[p] = t0; }
            else std::swap(sig[p], sig[q3]);
        }
    }
    for (int i = 0; i < N; i++) arr[i] = (sig[i] + b) % N;
    if (mode != 0) {
        int steps = 1 + rng() % 7; int bb[32];
        for (int t = 0; t < steps; t++) { Search::apply(arr, rng() % (2 * N), bb); memcpy(arr, bb, sizeof(int) * N); }
    }
}
int main(int argc, char **argv) {
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    std::string mode = argv[1];
    N = atoi(argv[2]);
    int X = N * N / 4, Dn = (X + 4) / 3;
    if (mode == "selftest") {
        u64 total = FACT[N];
        std::vector<uint8_t> dist(total);
        FILE *f = fopen(argv[3], "rb"); if (fread(dist.data(), 1, total, f) != total) return 1; fclose(f);
        int samples = atoi(argv[4]); unsigned seed = (unsigned)atoi(argv[5]);
        long long bad = 0, tested = 0, found_ok = 0, exh_ok = 0;
        #pragma omp parallel
        {
            std::mt19937 rng(seed + 1000u * omp_get_thread_num());
            Search S;
            #pragma omp for schedule(dynamic, 1)
            for (int it = 0; it < samples; it++) {
                int arr[32]; gen(rng, arr);
                int d = dist[rankp(arr)];
                // T = d must be FOUND; T = d - 2 must be EXHAUSTED
                int r1 = S.run(arr, d, 50000000LL);
                int r2 = (d >= 2) ? S.run(arr, d - 2, 50000000LL) : 0;
                #pragma omp critical
                { tested++; if (r1 == 1) found_ok++; else { bad++; printf("SELFTEST FAIL(found) d=%d r=%d ", d, r1); print_perm(arr); printf("\n"); }
                  if (r2 == 0) exh_ok++; else { bad++; printf("SELFTEST FAIL(exhaust) d=%d r=%d ", d, r2); print_perm(arr); printf("\n"); } }
            }
        }
        printf("selftest N=%d: tested=%lld  T=d found: %lld  T=d-2 exhausted: %lld  failures=%lld\n", N, tested, found_ok, exh_ok, bad);
        return 0;
    }
    if (mode == "run") {
        int samples = atoi(argv[3]); unsigned seed = (unsigned)atoi(argv[4]); long long mxn = atoll(argv[5]);
        int minLB = (argc > 6) ? atoi(argv[6]) : Dn - 1;
        long long cnt_found[64] = {0}, cnt_exh[64] = {0}, cnt_lim[64] = {0}, skipped = 0; long long maxn = 0;
        #pragma omp parallel
        {
            std::mt19937 rng(seed + 1000u * omp_get_thread_num());
            Search S;
            #pragma omp for schedule(dynamic, 1)
            for (int it = 0; it < samples; it++) {
                int arr[32]; int lb = 0; int tries = 0;
                do { gen(rng, arr); lb = lb_classflow(arr); tries++; } while (lb < minLB && tries < 2000);
                if (lb < minLB) {
                    #pragma omp atomic
                    skipped++;
                    continue; }
                int L = Lmin_of(arr);
                int r = S.run(arr, lb, mxn);
                #pragma omp critical
                {
                    if (r == 1) cnt_found[lb]++; else if (r == 0) cnt_exh[lb]++; else cnt_lim[lb]++;
                    if (S.nodes > maxn) maxn = S.nodes;
                    if (r != 1 || S.nodes > mxn / 4) {
                        printf("%s LB=%d D=%d L=%d nodes=%lld x=", r == 1 ? "HARD-FOUND" : (r == 0 ? "EXHAUSTED" : "LIMIT"), lb, Dn, L, S.nodes);
                        print_perm(arr); printf("\n"); fflush(stdout);
                    }
                }
            }
        }
        printf("campaign N=%d D=%d samples=%d skipped=%lld maxnodes_seen=%lld\n", N, Dn, samples, skipped, maxn);
        for (int lb = 0; lb < 64; lb++) if (cnt_found[lb] + cnt_exh[lb] + cnt_lim[lb])
            printf("   LB=%d: found=%lld exhausted=%lld limit=%lld\n", lb, cnt_found[lb], cnt_exh[lb], cnt_lim[lb]);
        return 0;
    }
    return 2;
}
