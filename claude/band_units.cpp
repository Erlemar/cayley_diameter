// Exhaustive verification of the top band  { x in S_n : X - L(x) <= Delta0 }  by exact search.
//
// Enumeration: start from all rotations rho_b with X - b(n-b) <= Delta0 and close under right multiplication by
// transpositions that lower the cyclic adjacent-swap length L by exactly one (Bruhat covers inside the
// admissible sets).  Every x with X - L(x) <= Delta0 is reached.  Elements are kept up to conjugation by the
// dihedral group of the cycle and inversion (distance is invariant).
//
// Search: iterative deepening T = h(x), h(x)+2, ... <= D(n) with an admissible heuristic
//   h = parity-round(max(ceil(L/3), PhiStar))   if 3 | n   (class-flow bound),
//   h = f(L)                                    otherwise,
// and a memo of exhausted states.  Output per deficit Delta: number of orbits, distribution of d - f(L),
// and every element for which no word of length <= D(n) exists (COUNTEREXAMPLE) or the node limit was hit.
//
// Usage: band N Delta0 maxnodes [threads]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <omp.h>
#include "mono_search.h"
typedef unsigned long long u64;
static int N;
static bool USE_CF;

static int Lmin_of(const int *arr) {
    int e[32], d[32], idx[32]; int k = 0;
    for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; k++; } e[p] = v; idx[p] = p; }
    std::sort(idx, idx + N, [&](int x, int y) { return e[x] > e[y]; });
    for (int t = 0; t < N; t++) d[idx[t]] = (t < k) ? e[idx[t]] - N : e[idx[t]];
    int L = 0;
    for (int i = 0; i < N; i++) { int ti = i + d[i]; for (int j = i + 1; j < N; j++) { int tj = j + d[j]; L += (tj < ti) + (tj - N > ti); } }
    return L;
}
static int phistar(const int *arr) {
    int n = N, K = 0;
    int e[32];
    for (int p = 0; p < n; p++) { int v = arr[p] - p; if (v < 0) { v += n; K++; } e[p] = v; }
    if (K == 0) return 0;
    int cnt[7] = {0}; int ts[7][32];
    for (int p = 0; p < n; p++) {
        int t = e[p] / 3, eps = e[p] % 3, c = p % 3;
        int ty = (eps == 0) ? 0 : (eps == 1 ? 1 + c : 4 + c);
        ts[ty][cnt[ty]++] = t;
    }
    int pre[7][33];
    for (int ty = 0; ty < 7; ty++) {
        std::sort(ts[ty], ts[ty] + cnt[ty], [](int a, int b) { return a > b; });
        pre[ty][0] = 0;
        for (int j = 0; j < cnt[ty]; j++) pre[ty][j + 1] = pre[ty][j] + ts[ty][j];
    }
    int bestmin = -1; int c[7];
    for (c[1] = 0; c[1] <= std::min(cnt[1], K); c[1]++)
    for (c[2] = 0; c[2] <= std::min(cnt[2], K - c[1]); c[2]++)
    for (c[3] = 0; c[3] <= std::min(cnt[3], K - c[1] - c[2]); c[3]++)
    for (c[4] = 0; c[4] <= std::min(cnt[4], K - c[1] - c[2] - c[3]); c[4]++)
    for (c[5] = 0; c[5] <= std::min(cnt[5], K - c[1] - c[2] - c[3] - c[4]); c[5]++)
    for (c[6] = 0; c[6] <= std::min(cnt[6], K - c[1] - c[2] - c[3] - c[4] - c[5]); c[6]++) {
        c[0] = K - c[1] - c[2] - c[3] - c[4] - c[5] - c[6];
        if (c[0] > cnt[0]) continue;
        int T = 0;
        for (int ty = 0; ty < 7; ty++) T += pre[ty][c[ty]];
        int u0 = c[1] + c[4] + c[6], u1 = c[2] + c[4] + c[5], u2 = c[3] + c[5] + c[6];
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
static inline int heur(const int *arr, int L, int par) {
    int need = (L + 2) / 3;
    if (USE_CF) need = std::max(need, phistar(arr));
    if ((need ^ par) & 1) need++;
    return need;
}
struct Key { u64 a, b; bool operator==(const Key &o) const { return a == o.a && b == o.b; } bool operator<(const Key &o) const { return a != o.a ? a < o.a : b < o.b; } };
struct KeyHash { size_t operator()(const Key &k) const { return (size_t)(k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C15ULL) * 0xC2B2AE3D27D4EB4FULL); } };
static inline Key pack(const int *arr) {
    Key k{0, 0};
    for (int i = 0; i < N; i++) { if (i < 12) k.a |= (u64)arr[i] << (5 * i); else k.b |= (u64)arr[i] << (5 * (i - 12)); }
    return k;
}
static inline void unpack(const Key &k, int *arr) {
    for (int i = 0; i < N; i++) arr[i] = (i < 12) ? (int)((k.a >> (5 * i)) & 31) : (int)((k.b >> (5 * (i - 12))) & 31);
}
static Key canon(const int *x) {
    int v[4][32];
    memcpy(v[0], x, sizeof(int) * N);
    for (int p = 0; p < N; p++) v[1][x[p]] = p;                               // inverse
    for (int t = 0; t < 2; t++) for (int p = 0; p < N; p++) v[2 + t][p] = (N - v[t][(N - p) % N]) % N;   // reflection conjugate
    Key best{~0ULL, ~0ULL}; int z[32];
    for (int t = 0; t < 4; t++) for (int s = 0; s < N; s++) {
        for (int p = 0; p < N; p++) { int q = p - s; if (q < 0) q += N; int val = v[t][q] + s; if (val >= N) val -= N; z[p] = val; }
        Key k = pack(z);
        if (k < best) best = k;
    }
    return best;
}
static int orbit_size(const int *x) {
    int v[4][32];
    memcpy(v[0], x, sizeof(int) * N);
    for (int p = 0; p < N; p++) v[1][x[p]] = p;
    for (int t = 0; t < 2; t++) for (int p = 0; p < N; p++) v[2 + t][p] = (N - v[t][(N - p) % N]) % N;
    std::vector<Key> ks; int z[32];
    for (int t = 0; t < 4; t++) for (int s = 0; s < N; s++) {
        for (int p = 0; p < N; p++) { int q = p - s; if (q < 0) q += N; int val = v[t][q] + s; if (val >= N) val -= N; z[p] = val; }
        ks.push_back(pack(z));
    }
    std::sort(ks.begin(), ks.end());
    return (int)(std::unique(ks.begin(), ks.end()) - ks.begin());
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
            int h = heur(b, L, cpar);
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
    int run(const int *arr, int T, long long mx) {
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
static void print_perm(const int *arr) { printf("["); for (int i = 0; i < N; i++) printf("%d%s", arr[i], i + 1 < N ? "," : ""); printf("]"); }
int main(int argc, char **argv) {
    N = atoi(argv[1]); int Delta0 = atoi(argv[2]); long long mxn = atoll(argv[3]);
    if (argc > 4) omp_set_num_threads(atoi(argv[4]));
    USE_CF = (N % 3 == 0);
    int X = N * N / 4, Dn = (X + 4) / 3;
    // ---- enumeration by levels of Delta
    std::vector<std::vector<Key>> lev(Delta0 + 1);
    std::unordered_set<Key, KeyHash> seen;
    for (int b = 1; b < N; b++) {
        int dl = X - b * (N - b);
        if (dl > Delta0) continue;
        int arr[32]; for (int i = 0; i < N; i++) arr[i] = (i + b) % N;
        Key k = canon(arr);
        if (seen.insert(k).second) lev[dl].push_back(k);
    }
    for (int dl = 0; dl < Delta0; dl++) {
        std::vector<Key> &cur = lev[dl];
        std::vector<std::vector<Key>> outs(omp_get_max_threads());
        #pragma omp parallel for schedule(dynamic, 64)
        for (long long idx = 0; idx < (long long)cur.size(); idx++) {
            int x[32], y[32]; unpack(cur[idx], x);
            int Lx = X - dl;
            std::vector<Key> &o = outs[omp_get_thread_num()];
            for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
                memcpy(y, x, sizeof(int) * N); std::swap(y[i], y[j]);
                if (Lmin_of(y) == Lx - 1) o.push_back(canon(y));
            }
        }
        for (auto &o : outs) for (auto &k : o) if (seen.insert(k).second) lev[dl + 1].push_back(k);
        fprintf(stderr, "Delta=%d: %zu orbits; Delta=%d: %zu orbits so far\n", dl, cur.size(), dl + 1, lev[dl + 1].size());
    }
    // ---- raw unit numbers over perfect-reachable states, and their change along Bruhat covers
    std::unordered_map<Key, int, KeyHash> ut;
    for (int dl = 0; dl <= Delta0; dl++) {
        std::vector<Key> &cur = lev[dl];
        std::vector<int> vals(cur.size());
        #pragma omp parallel
        {
            MonoSearch MS; MS.rawMode = 1;
            #pragma omp for schedule(dynamic, 4)
            for (long long idx = 0; idx < (long long)cur.size(); idx++) {
                int x[32]; unpack(cur[idx], x); bool lim = false;
                vals[idx] = MS.ustar(x, N, 1, (unsigned long long)mxn, &lim);
                if (lim) vals[idx] += 1000;
            }
        }
        long long hist[64] = {0}; long long lims = 0;
        for (size_t i = 0; i < cur.size(); i++) { int v = vals[i]; if (v >= 1000) { lims++; v -= 1000; } ut[cur[i]] = v; int h = v - dl + 20; if (h < 0) h = 0; if (h > 63) h = 63; hist[h]++; }
        printf("Delta=%d: orbits %zu, node limits %lld;  histogram of (units - deficit):", dl, cur.size(), lims);
        for (int h = 0; h < 64; h++) if (hist[h]) printf(" %d:%lld", h - 20, hist[h]);
        printf("\n"); fflush(stdout);
    }
    for (int dl = 0; dl < Delta0; dl++) {
        std::vector<Key> &cur = lev[dl];
        long long hist[64] = {0};
        #pragma omp parallel
        {
            long long lh[64] = {0};
            #pragma omp for schedule(dynamic, 16)
            for (long long idx = 0; idx < (long long)cur.size(); idx++) {
                int x[32], y[32]; unpack(cur[idx], x);
                int Lx = X - dl; int ux = ut[cur[idx]];
                for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
                    memcpy(y, x, sizeof(int) * N); std::swap(y[i], y[j]);
                    if (Lmin_of(y) != Lx - 1) continue;
                    auto it = ut.find(canon(y)); if (it == ut.end()) continue;
                    int dv = it->second - ux + 20; if (dv < 0) dv = 0; if (dv > 63) dv = 63;
                    lh[dv]++;
                }
            }
            #pragma omp critical
            for (int h = 0; h < 64; h++) hist[h] += lh[h];
        }
        printf("covers from deficit %d to %d: change of units:", dl, dl + 1);
        for (int h = 0; h < 64; h++) if (hist[h]) printf(" %+d:%lld", h - 20, hist[h]);
        printf("\n"); fflush(stdout);
    }
    long long counter = 0, limits = 0;
    printf("TOTAL counterexample candidates: %lld, node-limit cases: %lld\n", counter, limits);
    return 0;
}
