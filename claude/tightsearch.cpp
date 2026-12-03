// Exact bounded-depth search in Cay(S_n, wrapped 4-cycles) for n divisible by 3, using the class-flow
// lower bound as an admissible heuristic (IDA*-style DFS with a memo of exhausted states).
//
// Usage: tightsearch N T "p0,p1,...,p(N-1)" [maxnodes]
//   arr[pos] = token.  Searches for a word of at most T moves sorting arr to the identity.
//   T = 0 means T = class-flow lower bound of the start.
// Output: FOUND with the word, or EXHAUSTED (no word of length <= T exists), or NODE LIMIT.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <unordered_map>
typedef unsigned long long u64;
static int N;
static long long nodes = 0, maxnodes = 2000000000LL, lbevals = 0;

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
    lbevals++;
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
static std::unordered_map<Key, int, KeyHash> failed;   // state -> largest remaining budget proven insufficient
static std::vector<int> path;
static bool limit_hit = false;

static bool dfs(int *arr, int rem) {
    // arr is not the identity here unless checked
    bool isid = true;
    for (int i = 0; i < N; i++) if (arr[i] != i) { isid = false; break; }
    if (isid) return true;
    if (rem <= 0) return false;
    if (++nodes > maxnodes) { limit_hit = true; return false; }
    Key key = pack(arr);
    auto it = failed.find(key);
    if (it != failed.end() && it->second >= rem) return false;
    // children with heuristic
    struct Ch { int h, L, mv; };
    Ch ch[64]; int nc = 0;
    int b[32];
    for (int s = 0; s < N; s++) for (int dir = 0; dir < 2; dir++) {
        int p0 = s, p1 = (s + 1) % N, p2 = (s + 2) % N, p3 = (s + 3) % N;
        memcpy(b, arr, sizeof(int) * N);
        if (dir == 0) { b[p0] = arr[p1]; b[p1] = arr[p2]; b[p2] = arr[p3]; b[p3] = arr[p0]; }
        else          { b[p0] = arr[p3]; b[p1] = arr[p0]; b[p2] = arr[p1]; b[p3] = arr[p2]; }
        int L = Lmin_of(b);
        int fl = (L + 2 * (L % 3)) / 3;
        if (fl > rem - 1) continue;
        Key kc = pack(b);
        auto itc = failed.find(kc);
        if (itc != failed.end() && itc->second >= rem - 1) continue;
        int h = lb_classflow(b);
        if (h > rem - 1) continue;
        ch[nc++] = {h, L, 2 * s + dir};
    }
    std::sort(ch, ch + nc, [](const Ch &x, const Ch &y) { if (x.h != y.h) return x.h < y.h; return x.L < y.L; });
    for (int c = 0; c < nc; c++) {
        int s = ch[c].mv / 2, dir = ch[c].mv % 2;
        int p0 = s, p1 = (s + 1) % N, p2 = (s + 2) % N, p3 = (s + 3) % N;
        memcpy(b, arr, sizeof(int) * N);
        if (dir == 0) { b[p0] = arr[p1]; b[p1] = arr[p2]; b[p2] = arr[p3]; b[p3] = arr[p0]; }
        else          { b[p0] = arr[p3]; b[p1] = arr[p0]; b[p2] = arr[p1]; b[p3] = arr[p2]; }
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
int main(int argc, char **argv) {
    N = atoi(argv[1]);
    int T = atoi(argv[2]);
    int arr[32];
    { std::string s = argv[3]; int i = 0; size_t pos = 0; while (pos < s.size() && i < N) { size_t q = s.find(',', pos); if (q == std::string::npos) q = s.size(); arr[i++] = atoi(s.substr(pos, q - pos).c_str()); pos = q + 1; } if (i != N) { fprintf(stderr, "bad perm\n"); return 2; } }
    if (argc > 4) maxnodes = atoll(argv[4]);
    int X = N * N / 4, Dn = (X + 4) / 3;
    int L = Lmin_of(arr), lb = lb_classflow(arr);
    int fl = (L + 2 * (L % 3)) / 3;
    if (T == 0) T = lb;
    printf("N=%d D(N)=%d  L=%d f(L)=%d classflowLB=%d  threshold T=%d\n", N, Dn, L, fl, lb, T);
    fflush(stdout);
    bool ok = dfs(arr, T);
    if (ok) {
        printf("FOUND word of length %d:", (int)path.size());
        for (int mv : path) printf(" %d%c", mv / 2, (mv % 2) ? 'R' : 'L');
        printf("\n");
        // replay
        int a[32]; memcpy(a, arr, sizeof(int) * N);
        for (int mv : path) { int s = mv / 2, dir = mv % 2; int p0 = s, p1 = (s + 1) % N, p2 = (s + 2) % N, p3 = (s + 3) % N; int t0 = a[p0], t1 = a[p1], t2 = a[p2], t3 = a[p3];
            if (dir == 0) { a[p0] = t1; a[p1] = t2; a[p2] = t3; a[p3] = t0; } else { a[p0] = t3; a[p1] = t0; a[p2] = t1; a[p3] = t2; } }
        bool id = true; for (int i = 0; i < N; i++) if (a[i] != i) id = false;
        printf("replay check: %s\n", id ? "OK (sorted)" : "FAILED");
    } else if (limit_hit) printf("NODE LIMIT reached (%lld nodes) - inconclusive\n", nodes);
    else printf("EXHAUSTED: no word of length <= %d exists\n", T);
    printf("nodes=%lld lb_evals=%lld memo=%zu\n", nodes, lbevals, failed.size());
    return 0;
}
