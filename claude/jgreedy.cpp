// Deterministic right-jumps-only runs under the potential rule (no backtracking).
//
// rule 0: if some jump of type (a) between two tokens with codes not divisible by 3 exists, make the first one in
//         the scan order; otherwise make the first perfect right jump; otherwise stop.
// rule 1: the same with the perfect jumps first.
// The scan starts at position `origin`; all N origins are tried and the number of successful ones is reported.
// A run is successful if it ends in the sorted state.
//
// usage: jgreedy N rule        stdin lines "p0,p1,... l0 l1 ..."
#include <cstdio>
#include <cstdlib>
#include <cstring>
static int N, RULE;
static int t[64];
static inline int T(int q) { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } return t[r] + N * k; }
static inline void setT(int q, int v) { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } t[r] = v - N * k; }
static int code(int p) { int v = T(p), c = 0; for (int q = p + 1; q <= p + 3 * N; q++) if (T(q) < v) c++; return c; }
static bool sorted() { for (int i = 0; i < N; i++) if (t[i] != i) return false; return true; }
static bool findA(int origin, int &sOut) {
    for (int i = 0; i < N; i++) {
        int s = origin + i;
        int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
        int sm = (v1 < v0) + (v2 < v0) + (v3 < v0);
        if (sm != 2) continue;
        int j = (v1 > v0) ? 1 : ((v2 > v0) ? 2 : 3);
        if (code(s) % 3 == 0 || code(s + j) % 3 == 0) continue;
        sOut = s; return true;
    }
    return false;
}
static bool findP(int origin, int &sOut) {
    for (int i = 0; i < N; i++) {
        int s = origin + i;
        int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
        if (v1 < v0 && v2 < v0 && v3 < v0) { sOut = s; return true; }
    }
    return false;
}
static void jump(int s) { int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3); setT(s, v1); setT(s + 1, v2); setT(s + 2, v3); setT(s + 3, v0); }
int main(int argc, char **argv) {
    N = atoi(argv[1]); RULE = atoi(argv[2]);
    char line[8192];
    while (fgets(line, sizeof line, stdin)) {
        int arr[64]; char *q = line; bool okp = true;
        for (int i = 0; i < N; i++) { char *e; arr[i] = (int)strtol(q, &e, 10); if (e == q) { okp = false; break; } q = e; if (*q == (char)44) q++; }
        if (!okp) continue;
        bool left[64]; for (int i = 0; i < N; i++) left[i] = false;
        while (true) { char *e; long v = strtol(q, &e, 10); if (e == q) break; left[v] = true; q = e; }
        int t0[64];
        for (int p = 0; p < N; p++) { int ev = arr[p] - p; if (ev < 0) ev += N; t0[p] = p + ev - (left[p] ? N : 0); }
        int good = 0;
        for (int origin = 0; origin < N; origin++) {
            for (int p = 0; p < N; p++) t[p] = t0[p];
            int guard = 0;
            while (!sorted() && guard++ < 100000) {
                int s;
                bool a = false, pf = false;
                if (RULE == 0) { a = findA(origin, s); if (!a) pf = findP(origin, s); }
                else { pf = findP(origin, s); if (!pf) a = findA(origin, s); }
                if (!a && !pf) break;
                jump(s);
            }
            if (sorted()) good++;
        }
        printf("origins ok %d of %d\n", good, N);
        fflush(stdout);
    }
    return 0;
}
