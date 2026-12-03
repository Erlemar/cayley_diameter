// Search for words made of
//   perfect right jumps,
//   perfect left jumps (optional; optionally only those that do not raise Psi),
//   right jumps of type (a) (optionally only between two tokens whose codes are not divisible by 3),
// with at most B jumps of type (a), in a fixed binary lift.   Psi = sum psi(code mod 3), psi(1) = 2, psi(2) = 1.
//
// usage: psi_search N kmode amode maxnodes Bmax
//   kmode 0: no left jumps, 1: any perfect left jump, 2: perfect left jumps that do not raise Psi
//   amode 0: any jump of type (a), 1: potential rule
// stdin lines: "p0,p1,... l0 l1 ..."   (permutation, left-movers).  For each line the least B <= Bmax for which
// a word exists is printed (or NONE / LIMIT), with the lift length and Psi.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
typedef unsigned long long u64;
static int N, KMODE, AMODE, BUDGET;
static int t[64];
static u64 nodes, maxnodes; static bool limitHit;
static std::unordered_set<u64> dead;
static inline int T(int q) { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } return t[r] + N * k; }
static inline void setT(int q, int v) { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } t[r] = v - N * k; }
static int code(int p) { int v = T(p), c = 0; for (int q = p + 1; q <= p + 3 * N; q++) if (T(q) < v) c++; return c; }
static inline int psi(int c) { int r = c % 3; return r == 1 ? 2 : (r == 2 ? 1 : 0); }
static u64 key(int used) { u64 h = 1469598103934665603ULL ^ ((u64)used * 0x9E3779B97F4A7C15ULL); for (int i = 0; i < N; i++) { h ^= (u64)(t[i] + 512); h *= 1099511628211ULL; h ^= h >> 29; } return h; }
static bool sorted() { for (int i = 0; i < N; i++) if (t[i] != i) return false; return true; }
static bool dfs(int used) {
    if (sorted()) return true;
    if (++nodes > maxnodes) { limitHit = true; return false; }
    u64 k = key(used);
    if (dead.count(k)) return false;
    for (int s = 0; s < N; s++) {
        int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
        if (v1 < v0 && v2 < v0 && v3 < v0) {
            setT(s, v1); setT(s + 1, v2); setT(s + 2, v3); setT(s + 3, v0);
            bool ok = dfs(used);
            setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
            if (ok) return true;
            if (limitHit) return false;
        }
    }
    if (KMODE) {
        for (int s = 0; s < N; s++) {
            int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
            if (!(v0 > v3 && v1 > v3 && v2 > v3)) continue;
            if (KMODE == 2) {
                int c0 = code(s), c1 = code(s + 1), c2 = code(s + 2);
                int before = psi(c0) + psi(c1) + psi(c2), after = psi(c0 - 1) + psi(c1 - 1) + psi(c2 - 1);
                if (after > before) continue;
            }
            setT(s, v3); setT(s + 1, v0); setT(s + 2, v1); setT(s + 3, v2);
            bool ok = dfs(used);
            setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
            if (ok) return true;
            if (limitHit) return false;
        }
    }
    if (used < BUDGET) {
        for (int s = 0; s < N; s++) {
            int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
            int sm = (v1 < v0) + (v2 < v0) + (v3 < v0);
            if (sm != 2) continue;
            if (AMODE == 1) {
                int j = (v1 > v0) ? 1 : ((v2 > v0) ? 2 : 3);
                if (code(s) % 3 == 0 || code(s + j) % 3 == 0) continue;
            }
            setT(s, v1); setT(s + 1, v2); setT(s + 2, v3); setT(s + 3, v0);
            bool ok = dfs(used + 1);
            setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
            if (ok) return true;
            if (limitHit) return false;
        }
    }
    dead.insert(k);
    return false;
}
int main(int argc, char **argv) {
    N = atoi(argv[1]); KMODE = atoi(argv[2]); AMODE = atoi(argv[3]); maxnodes = strtoull(argv[4], 0, 10);
    int Bmax = atoi(argv[5]);
    char line[8192];
    while (fgets(line, sizeof line, stdin)) {
        int arr[64]; char *q = line; bool okp = true;
        for (int i = 0; i < N; i++) { char *e; arr[i] = (int)strtol(q, &e, 10); if (e == q) { okp = false; break; } q = e; if (*q == (char)44) q++; }
        if (!okp) continue;
        bool left[64]; for (int i = 0; i < N; i++) left[i] = false;
        while (true) { char *e; long v = strtol(q, &e, 10); if (e == q) break; left[v] = true; q = e; }
        int t0[64];
        for (int p = 0; p < N; p++) { int ev = arr[p] - p; if (ev < 0) ev += N; t0[p] = p + ev - (left[p] ? N : 0); }
        for (int p = 0; p < N; p++) t[p] = t0[p];
        int l = 0, ps = 0;
        for (int p = 0; p < N; p++) { int c = code(p); l += c; ps += psi(c); }
        int found = -1; bool lim = false;
        for (int B = (l % 3 == 0 ? 0 : (l % 3)); B <= Bmax; B += 3) {
            for (int p = 0; p < N; p++) t[p] = t0[p];
            BUDGET = B; nodes = 0; limitHit = false; dead.clear();
            if (dfs(0)) { found = B; break; }
            if (limitHit) { lim = true; }
        }
        if (found >= 0) printf("len=%d psi=%d B=%d%s\n", l, ps, found, lim ? " (a smaller B hit the limit)" : "");
        else printf("len=%d psi=%d %s\n", l, ps, lim ? "LIMIT" : "NONE");
        fflush(stdout);
    }
    return 0;
}
