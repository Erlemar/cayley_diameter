// Right-jumps-only search in a fixed binary lift, with the potential rule.
//
// Moves: the token at s jumps over the next three.
//   perfect   : it is larger than all three                                  (length -3)
//   type (a)  : it is larger than exactly two; allowed only if the code of the jumper and the code of the passed
//               larger token are both not divisible by 3                      (length -1)
// With this rule every move of type (a) lowers  sum over tokens of psi(code mod 3)  by 2, psi(1) = 2, psi(2) = 1.
// mode 0: all orders (depth-first search with memo);  mode 1: a move of type (a) only when no perfect jump exists.
//
// usage: jonly N mode maxnodes        reads lines "p0,p1,...  l0 l1 l2 ..." (permutation, then the left-movers)
// prints for each line: the lift length, sum psi, and FOUND <number of type (a) moves> or NONE / LIMIT.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
typedef unsigned long long u64;
static int N, MODE, BUDGET, USED;
static int t[64];
static u64 nodes, maxnodes; static bool limitHit;
static std::unordered_set<u64> dead;
static std::vector<int> word;
static inline int T(int q) { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } return t[r] + N * k; }
static inline void setT(int q, int v) { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } t[r] = v - N * k; }
static int code(int p) { int v = T(p), c = 0; for (int q = p + 1; q <= p + 3 * N; q++) if (T(q) < v) c++; return c; }
static u64 key() { u64 h = 1469598103934665603ULL ^ ((u64)USED * 0x9E3779B97F4A7C15ULL); for (int i = 0; i < N; i++) { h ^= (u64)(t[i] + 512); h *= 1099511628211ULL; h ^= h >> 29; } return h; }
static bool sorted() { for (int i = 0; i < N; i++) if (t[i] != i) return false; return true; }
static bool sweepable() {
    int c[64];
    for (int p = 0; p < N; p++) { c[p] = code(p); if (c[p] % 3) return false; }
    for (int p = 0; p < N; p++) if (c[p] == 0 && c[(p + 1) % N] == 0 && c[(p + 2) % N] == 0) return true;
    return false;
}
static bool dfs() {
    if (sorted()) return true;
    if (MODE == 4 && sweepable()) return true;
    if (++nodes > maxnodes) { limitHit = true; return false; }
    u64 k = key();
    if (dead.count(k)) return false;
    bool anyPerfect = false;
    bool anyA = false;
    if (MODE == 3) {
        for (int s = 0; s < N && !anyA; s++) {
            int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
            int sm = (v1 < v0) + (v2 < v0) + (v3 < v0);
            if (sm != 2) continue;
            int j = (v1 > v0) ? 1 : ((v2 > v0) ? 2 : 3);
            if (code(s) % 3 != 0 && code(s + j) % 3 != 0) anyA = true;
        }
    }
    for (int s = 0; s < N && !(MODE == 3 && anyA); s++) {
        int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
        if (v1 < v0 && v2 < v0 && v3 < v0) {
            anyPerfect = true;
            setT(s, v1); setT(s + 1, v2); setT(s + 2, v3); setT(s + 3, v0);
            word.push_back(s);
            bool ok = dfs();
            setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
            if (ok) return true;
            word.pop_back();
            if (limitHit) return false;
        }
    }
    if (MODE == 0 || MODE == 2 || MODE == 3 || MODE == 4 || !anyPerfect) {
        for (int s = 0; s < N; s++) {
            int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
            int sm = (v1 < v0) + (v2 < v0) + (v3 < v0);
            if (sm != 2) continue;
            int j = (v1 > v0) ? 1 : ((v2 > v0) ? 2 : 3);
            if (MODE == 2) { if (USED >= BUDGET) continue; }
            else if (code(s) % 3 == 0 || code(s + j) % 3 == 0) continue;
            USED++;
            setT(s, v1); setT(s + 1, v2); setT(s + 2, v3); setT(s + 3, v0);
            word.push_back(s + 1000);
            bool ok = dfs();
            USED--;
            setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
            if (ok) return true;
            word.pop_back();
            if (limitHit) return false;
        }
    }
    dead.insert(k);
    return false;
}
int main(int argc, char **argv) {
    N = atoi(argv[1]); MODE = atoi(argv[2]); maxnodes = strtoull(argv[3], 0, 10);
    char line[8192];
    while (fgets(line, sizeof line, stdin)) {
        int arr[64]; char *q = line; bool okp = true;
        for (int i = 0; i < N; i++) { char *e; arr[i] = (int)strtol(q, &e, 10); if (e == q) { okp = false; break; } q = e; if (*q == (char)44) q++; }
        if (!okp) continue;
        bool left[64]; for (int i = 0; i < N; i++) left[i] = false;
        while (true) { char *e; long v = strtol(q, &e, 10); if (e == q) break; left[v] = true; q = e; }
        for (int p = 0; p < N; p++) { int ev = arr[p] - p; if (ev < 0) ev += N; t[p] = p + ev - (left[p] ? N : 0); }
        int l = 0, psi = 0;
        for (int p = 0; p < N; p++) { int c = code(p); l += c; int r = c % 3; psi += (r == 1) ? 2 : ((r == 2) ? 1 : 0); }
        nodes = 0; limitHit = false; dead.clear(); word.clear(); USED = 0; BUDGET = psi / 2;
        bool ok = dfs();
        int na = 0; for (size_t i = 0; i < word.size(); i++) if (word[i] >= 1000) na++;
        if (ok) { printf("len=%d psi=%d FOUND typeA=%d moves=%d word:", l, psi, na, (int)word.size());
            for (size_t i = 0; i < word.size(); i++) printf(" %d%s", word[i] % 1000, word[i] >= 1000 ? "*" : "");
            printf("\n"); }
        else printf("len=%d psi=%d %s\n", l, psi, limitHit ? "LIMIT" : "NONE");
        fflush(stdout);
    }
    return 0;
}
