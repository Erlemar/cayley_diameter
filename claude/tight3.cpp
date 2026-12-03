// tight3 = tight2 with the class-flow bound switched off when n is not divisible by 3 (there it is not a lower bound).
// Exact bounded search with a FAST class-flow heuristic (valid for n divisible by 3, any n up to 30).
//
// Lower bound used:  LB'(x) = parity-round( max( PhiStar(x), ceil(L(x)/3) ) ),
//   PhiStar = min over binary lifts of max_k Phi_k  (computed exactly by enumerating how many left-movers
//             are taken from each of the 7 "extra pattern" types; inside a type the largest t are taken),
//   L = minimal cyclic adjacent-swap length.
// LB' <= d(x):  every word of m moves has m >= Phi_k(w) for its own lift w and 3m >= l(w) >= L, m = L mod 2.
//
// Modes:
//   tight2 one N T "perm" [maxnodes]                       single instance (T=0: T = LB')
//   tight2 selftest 12 dist_n12.bin samples seed
//   tight2 run N samples seed maxnodes [minLB] [gen]        campaign (gen: 0 mixed, 1 class-avoiding defects)
//   tight2 family N                                        the class-0 swap family rho_{n/2} * prod (3j,3j+1)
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
// PhiStar: min over K-subsets S (left movers) of max_k Phi_k(S),  Phi_k(S) = K*n/3 - sum_{i in S} r_{i,k}
static int phistar(const int *arr) {
    if (N % 3 != 0) return 0;        // tight3: the class-flow bound needs 3 | n; without it only f(L) is used
    int n = N, K = 0;
    int e[32];
    for (int p = 0; p < n; p++) { int v = arr[p] - p; if (v < 0) { v += n; K++; } e[p] = v; }
    if (K == 0) return 0;
    // types: 0 none; 1,2,3: extra in class c=0,1,2; 4,5,6: extras in classes (c,c+1) for c=0,1,2
    std::vector<int> ts[7];
    for (int p = 0; p < n; p++) {
        int t = e[p] / 3, eps = e[p] % 3, c = p % 3;
        int ty = (eps == 0) ? 0 : (eps == 1 ? 1 + c : 4 + c);
        ts[ty].push_back(t);
    }
    int pre[7][32]; int sz[7];
    for (int ty = 0; ty < 7; ty++) {
        std::sort(ts[ty].begin(), ts[ty].end(), [](int a, int b) { return a > b; });
        sz[ty] = (int)ts[ty].size(); pre[ty][0] = 0;
        for (int j = 0; j < sz[ty]; j++) pre[ty][j + 1] = pre[ty][j] + ts[ty][j];
    }
    int bestmin = -1;   // maximise min_k sum_S r_{i,k}
    int c[7];
    // enumerate counts c[0..6] with sum K
    for (c[1] = 0; c[1] <= std::min(sz[1], K); c[1]++)
    for (c[2] = 0; c[2] <= std::min(sz[2], K - c[1]); c[2]++)
    for (c[3] = 0; c[3] <= std::min(sz[3], K - c[1] - c[2]); c[3]++)
    for (c[4] = 0; c[4] <= std::min(sz[4], K - c[1] - c[2] - c[3]); c[4]++)
    for (c[5] = 0; c[5] <= std::min(sz[5], K - c[1] - c[2] - c[3] - c[4]); c[5]++)
    for (c[6] = 0; c[6] <= std::min(sz[6], K - c[1] - c[2] - c[3] - c[4] - c[5]); c[6]++) {
        c[0] = K - c[1] - c[2] - c[3] - c[4] - c[5] - c[6];
        if (c[0] > sz[0]) continue;
        int T = 0;
        for (int ty = 0; ty < 7; ty++) T += pre[ty][c[ty]];
        int u0 = c[1] + c[4] + c[6];          // class 0: type {0}, {0,1}, {2,0}
        int u1 = c[2] + c[4] + c[5];          // class 1: {1}, {0,1}, {1,2}
        int u2 = c[3] + c[5] + c[6];          // class 2: {2}, {1,2}, {2,0}
        int mn = T + std::min(u0, std::min(u1, u2));
        if (mn > bestmin) bestmin = mn;
    }
    return K * n / 3 - bestmin;
}
static inline int parity_of(const int *arr) {
    bool seen[32] = {false}; int cyc = 0;
    for (int i = 0; i < N; i++) if (!seen[i]) { cyc++; int j = i; while (!seen[j]) { seen[j] = true; j = arr[j]; } }
    return (N - cyc) & 1;
}
static inline int lb_fast_given(int L, int ps, int par) {
    int need = std::max(ps, (L + 2) / 3);
    if ((need ^ par) & 1) need++;
    return need;
}
static int lb_fast(const int *arr) { return lb_fast_given(Lmin_of(arr), phistar(arr), parity_of(arr)); }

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
    bool dfs(const int *arr, int rem, int par) {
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
        int cpar = par ^ 1;
        for (int mv = 0; mv < 2 * N; mv++) {
            apply(arr, mv, b);
            int L = Lmin_of(b);
            int fl = (L + 2 * (L % 3)) / 3;
            if (fl > rem - 1) continue;
            Key kc = pack(b);
            auto itc = failed.find(kc);
            if (itc != failed.end() && itc->second >= rem - 1) continue;
            int h = lb_fast_given(L, phistar(b), cpar);
            if (h > rem - 1) continue;
            ch[nc++] = {h, L, mv};
        }
        std::sort(ch, ch + nc, [](const Ch &x, const Ch &y) { if (x.h != y.h) return x.h < y.h; return x.L < y.L; });
        for (int c = 0; c < nc; c++) {
            apply(arr, ch[c].mv, b);
            path.push_back(ch[c].mv);
            int bb[32]; memcpy(bb, b, sizeof(int) * N);
            if (dfs(bb, rem - 1, cpar)) return true;
            path.pop_back();
            if (limit_hit) return false;
        }
        int &f = failed[key];
        if (f < rem) f = rem;
        return false;
    }
    int run(const int *arr, int T, long long mx) {    // 1 found, 0 exhausted, -1 limit
        failed.clear(); path.clear(); nodes = 0; maxnodes = mx; limit_hit = false;
        bool ok = dfs(arr, T, parity_of(arr));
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
static void gen(std::mt19937 &rng, int *arr, int gmode) {
    int half = N / 2;
    int b = half;
    if (gmode == 0 && rng() % 4 == 0) b = half + (int)(rng() % 3) - 1;
    int sig[32];
    for (int i = 0; i < N; i++) sig[i] = i;
    int mode = (gmode == 1) ? 0 : (int)(rng() % 3);
    if (mode != 1) {
        int nd = 1 + rng() % (N / 2);
        int avoid = rng() % 3;
        for (int t = 0; t < nd; t++) {
            int p = rng() % N; int kind = rng() % 6;
            if (gmode == 1) { p = 3 * (rng() % (N / 3)) + ((avoid + 1 + rng() % 2) % 3); }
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
    if (mode == "one") {
        int T = atoi(argv[3]); int arr[32];
        { std::string s = argv[4]; int i = 0; size_t pos = 0; while (pos < s.size() && i < N) { size_t q = s.find(',', pos); if (q == std::string::npos) q = s.size(); arr[i++] = atoi(s.substr(pos, q - pos).c_str()); pos = q + 1; } }
        long long mx = (argc > 5) ? atoll(argv[5]) : 100000000LL;
        int L = Lmin_of(arr), ps = phistar(arr), lb = lb_fast(arr);
        if (T == 0) T = lb;
        printf("N=%d D=%d L=%d f(L)=%d PhiStar=%d LB'=%d T=%d\n", N, Dn, L, (L + 2 * (L % 3)) / 3, ps, lb, T); fflush(stdout);
        Search S; int r = S.run(arr, T, mx);
        if (r == 1) { printf("FOUND %d moves:", (int)S.path.size()); for (int mv : S.path) printf(" %d%c", mv / 2, (mv % 2) ? 'R' : 'L'); printf("\n"); }
        else printf(r == 0 ? "EXHAUSTED: no word of length <= %d\n" : "NODE LIMIT (T=%d)\n", T);
        printf("nodes=%lld memo=%zu\n", S.nodes, S.failed.size());
        return 0;
    }
    if (mode == "selftest") {
        u64 total = FACT[N];
        std::vector<uint8_t> dist(total);
        FILE *f = fopen(argv[3], "rb"); if (fread(dist.data(), 1, total, f) != total) return 1; fclose(f);
        int samples = atoi(argv[4]); unsigned seed = (unsigned)atoi(argv[5]);
        long long bad = 0, tested = 0, lbbad = 0;
        #pragma omp parallel
        {
            std::mt19937 rng(seed + 1000u * omp_get_thread_num());
            Search S;
            #pragma omp for schedule(dynamic, 1)
            for (int it = 0; it < samples; it++) {
                int arr[32]; gen(rng, arr, it % 2);
                int d = dist[rankp(arr)];
                int lb = lb_fast(arr);
                int r1 = S.run(arr, d, 50000000LL);
                int r2 = (d >= 2) ? S.run(arr, d - 2, 50000000LL) : 0;
                #pragma omp critical
                { tested++; if (lb > d) lbbad++; if (r1 != 1) { bad++; printf("FAIL(found) d=%d ", d); print_perm(arr); printf("\n"); }
                  if (r2 != 0) { bad++; printf("FAIL(exhaust) d=%d ", d); print_perm(arr); printf("\n"); } }
            }
        }
        printf("selftest N=%d: tested=%lld failures=%lld  LB'>d violations=%lld\n", N, tested, bad, lbbad);
        return 0;
    }
    if (mode == "run") {
        int samples = atoi(argv[3]); unsigned seed = (unsigned)atoi(argv[4]); long long mxn = atoll(argv[5]);
        int minLB = (argc > 6) ? atoi(argv[6]) : Dn - 1;
        int gmode = (argc > 7) ? atoi(argv[7]) : 0;
        long long cf[64] = {0}, ce[64] = {0}, cl[64] = {0}, skipped = 0; long long maxn = 0;
        #pragma omp parallel
        {
            std::mt19937 rng(seed + 1000u * omp_get_thread_num());
            Search S;
            #pragma omp for schedule(dynamic, 1)
            for (int it = 0; it < samples; it++) {
                int arr[32]; int lb = 0; int tries = 0;
                do { gen(rng, arr, gmode); lb = lb_fast(arr); tries++; } while (lb < minLB && tries < 5000);
                if (lb < minLB) {
                    #pragma omp atomic
                    skipped++;
                    continue; }
                int L = Lmin_of(arr);
                int r = S.run(arr, lb, mxn);
                #pragma omp critical
                {
                    if (r == 1) cf[lb]++; else if (r == 0) ce[lb]++; else cl[lb]++;
                    if (S.nodes > maxn) maxn = S.nodes;
                    if (r != 1 || S.nodes > mxn / 4) {
                        printf("%s LB=%d D=%d L=%d nodes=%lld x=", r == 1 ? "HARD-FOUND" : (r == 0 ? "EXHAUSTED" : "LIMIT"), lb, Dn, L, S.nodes);
                        print_perm(arr); printf("\n"); fflush(stdout);
                    }
                }
            }
        }
        printf("campaign N=%d D=%d samples=%d skipped=%lld maxnodes_seen=%lld gen=%d\n", N, Dn, samples, skipped, maxn, gmode);
        for (int lb = 0; lb < 64; lb++) if (cf[lb] + ce[lb] + cl[lb])
            printf("   LB=%d: found=%lld exhausted=%lld limit=%lld\n", lb, cf[lb], ce[lb], cl[lb]);
        return 0;
    }
    if (mode == "adv") {
        // adversarial hill-climb inside C = { x : LB'(x) >= D-1 } maximising the node count of the tight search
        int iters = atoi(argv[3]); unsigned seed = (unsigned)atoi(argv[4]); long long mxn = atoll(argv[5]);
        long long gmax = 0; long long nexh = 0, nlim = 0, nrun = 0;
        #pragma omp parallel
        {
            std::mt19937 rng(seed + 1000u * omp_get_thread_num());
            Search S;
            int cur[32]; long long curn = -1; int curlb = 0;
            int tries = 0;
            do { gen(rng, cur, rng() % 2); curlb = lb_fast(cur); tries++; } while (curlb < Dn - 1 && tries < 100000);
            if (curlb >= Dn - 1) { S.run(cur, curlb, mxn); curn = S.nodes; }
            #pragma omp for schedule(dynamic, 1)
            for (int it = 0; it < iters; it++) {
                if (curn < 0) continue;
                int y[32], b[32]; memcpy(y, cur, sizeof(int) * N);
                int nm = 1 + rng() % 2;
                for (int t = 0; t < nm; t++) {
                    if (rng() % 2) { Search::apply(y, rng() % (2 * N), b); memcpy(y, b, sizeof(int) * N); }
                    else { int p = rng() % N, q = (p + 1 + rng() % 3) % N; std::swap(y[p], y[q]); }
                }
                int lb = lb_fast(y);
                if (lb < Dn - 1 || lb > Dn) continue;
                int r = S.run(y, lb, mxn);
                long long nn = S.nodes;
                #pragma omp critical
                {
                    nrun++;
                    if (r == 0) { nexh++; printf("EXHAUSTED LB=%d D=%d L=%d nodes=%lld x=", lb, Dn, Lmin_of(y), nn); print_perm(y); printf("\n"); fflush(stdout); }
                    if (r == -1) { nlim++; printf("LIMIT LB=%d D=%d L=%d nodes=%lld x=", lb, Dn, Lmin_of(y), nn); print_perm(y); printf("\n"); fflush(stdout); }
                    if (nn > gmax) { gmax = nn; printf("new max nodes=%lld (res=%d) LB=%d L=%d x=", nn, r, lb, Lmin_of(y)); print_perm(y); printf("\n"); fflush(stdout); }
                }
                if (nn >= curn || rng() % 8 == 0) { memcpy(cur, y, sizeof(int) * N); curn = nn; curlb = lb; }
            }
        }
        printf("adv N=%d D=%d runs=%lld exhausted=%lld limit=%lld max nodes=%lld\n", N, Dn, nrun, nexh, nlim, gmax);
        return 0;
    }
    if (mode == "walk") {
        // Markov chain inside C = { x : D-1 <= LB'(x) <= D }: proposals are generator moves, adjacent swaps and
        // arbitrary transpositions; every state reached is tested by the tight search.
        int steps = atoi(argv[3]); unsigned seed = (unsigned)atoi(argv[4]); long long mxn = atoll(argv[5]);
        long long cf[64] = {0}, ce[64] = {0}, cl[64] = {0}; long long maxn = 0; long long minL = 1 << 30;
        #pragma omp parallel
        {
            std::mt19937 rng(seed + 1000u * omp_get_thread_num());
            Search S;
            int cur[32];
            int b0 = N / 2;
            for (int i = 0; i < N; i++) cur[i] = (i + b0) % N;
            #pragma omp for schedule(dynamic, 1)
            for (int it = 0; it < steps; it++) {
                int y[32], b[32]; memcpy(y, cur, sizeof(int) * N);
                int kind = rng() % 4;
                if (kind == 0) { Search::apply(y, rng() % (2 * N), b); memcpy(y, b, sizeof(int) * N); }
                else if (kind == 1) { int p = rng() % N; std::swap(y[p], y[(p + 1) % N]); }
                else if (kind == 2) { int p = rng() % N, q = rng() % N; std::swap(y[p], y[q]); }
                else { int p = rng() % N, q = (p + 2 + rng() % 4) % N; std::swap(y[p], y[q]); }
                int lb = lb_fast(y);
                if (lb < Dn - 1 || lb > Dn) continue;
                memcpy(cur, y, sizeof(int) * N);
                int L = Lmin_of(y);
                int r = S.run(y, lb, mxn);
                #pragma omp critical
                {
                    if (r == 1) cf[lb]++; else if (r == 0) ce[lb]++; else cl[lb]++;
                    if (S.nodes > maxn) maxn = S.nodes;
                    if (L < minL) minL = L;
                    if (r != 1) { printf("%s LB=%d D=%d L=%d nodes=%lld x=", r == 0 ? "EXHAUSTED" : "LIMIT", lb, Dn, L, S.nodes); print_perm(y); printf("\n"); fflush(stdout); }
                }
            }
        }
        printf("walk N=%d D=%d steps=%d maxnodes_seen=%lld min L visited=%lld (X=%d)\n", N, Dn, steps, maxn, minL, X);
        for (int lb = 0; lb < 64; lb++) if (cf[lb] + ce[lb] + cl[lb])
            printf("   LB=%d: found=%lld exhausted=%lld limit=%lld\n", lb, cf[lb], ce[lb], cl[lb]);
        return 0;
    }
    if (mode == "run2") {
        // iterative deepening: for x with LB'(x) >= minLB, try T = LB', LB'+2, ... up to the largest T <= D of the
        // right parity.  "EXHAUSTED-ALL" means d(x) > D(n): a counterexample to the diameter conjecture.
        int samples = atoi(argv[3]); unsigned seed = (unsigned)atoi(argv[4]); long long mxn = atoll(argv[5]);
        int minLB = atoi(argv[6]); int gmode = (argc > 7) ? atoi(argv[7]) : 0; int maxLB = (argc > 8) ? atoi(argv[8]) : 1000;
        long long stat[64][8]; memset(stat, 0, sizeof(stat));   // [LB][excess/2] found; index 6 = exhausted-all, 7 = limit
        long long maxn = 0, skipped = 0;
        #pragma omp parallel
        {
            std::mt19937 rng(seed + 1000u * omp_get_thread_num());
            Search S;
            #pragma omp for schedule(dynamic, 1)
            for (int it = 0; it < samples; it++) {
                int arr[32]; int lb = 0; int tries = 0;
                do { gen(rng, arr, gmode); lb = lb_fast(arr); tries++; } while ((lb < minLB || lb > maxLB) && tries < 5000);
                if (lb < minLB || lb > maxLB) {
                    #pragma omp atomic
                    skipped++;
                    continue; }
                int L = Lmin_of(arr);
                int outcome = 6; long long nn = 0; int Tfound = -1;
                for (int T = lb; T <= Dn; T += 2) {
                    int r = S.run(arr, T, mxn);
                    nn += S.nodes;
                    if (r == 1) { outcome = (T - lb) / 2; Tfound = T; break; }
                    if (r == -1) { outcome = 7; break; }
                }
                #pragma omp critical
                {
                    stat[lb][outcome]++;
                    if (nn > maxn) maxn = nn;
                    if (outcome >= 6 || nn > mxn / 2) {
                        printf("%s LB=%d D=%d L=%d Tfound=%d nodes=%lld x=", outcome == 6 ? "EXHAUSTED-ALL(COUNTEREXAMPLE?)" : (outcome == 7 ? "LIMIT" : "HARD-FOUND"), lb, Dn, L, Tfound, nn);
                        print_perm(arr); printf("\n"); fflush(stdout);
                    }
                }
            }
        }
        printf("run2 N=%d D=%d samples=%d skipped=%lld maxnodes_seen=%lld gen=%d\n", N, Dn, samples, skipped, maxn, gmode);
        for (int lb = 0; lb < 64; lb++) { long long tot = 0; for (int k = 0; k < 8; k++) tot += stat[lb][k]; if (!tot) continue;
            printf("   LB'=%d: d=LB': %lld  d=LB'+2: %lld  d=LB'+4: %lld  exhausted-all: %lld  limit: %lld\n", lb, stat[lb][0], stat[lb][1], stat[lb][2], stat[lb][6], stat[lb][7]); }
        return 0;
    }
    if (mode == "family") {
        // rho_{n/2} * product of swaps (3j,3j+1), j in a subset: all subsets of size r for r = 1..n/3 (one per size)
        int half = N / 2; long long mxn = (argc > 3) ? atoll(argv[3]) : 20000000LL;
        for (int r = 1; r <= N / 3; r++) {
            int sig[32]; for (int i = 0; i < N; i++) sig[i] = i;
            for (int j = 0; j < r; j++) std::swap(sig[3 * j], sig[3 * j + 1]);
            int arr[32]; for (int i = 0; i < N; i++) arr[i] = (sig[i] + half) % N;
            int L = Lmin_of(arr), ps = phistar(arr), lb = lb_fast(arr);
            Search S; int res = S.run(arr, lb, mxn);
            printf("N=%d r=%d swaps: L=%d f(L)=%d PhiStar=%d LB'=%d D=%d -> %s (nodes %lld)\n", N, r, L, (L + 2 * (L % 3)) / 3, ps, lb, Dn,
                   res == 1 ? "FOUND at LB' (d = LB')" : (res == 0 ? "EXHAUSTED at LB'" : "LIMIT"), S.nodes);
            fflush(stdout);
        }
        return 0;
    }
    return 2;
}
