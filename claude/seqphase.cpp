// Sequential start phases on rings: right jumps only, potential rule (perfect jumps, and jumps of type (a) between
// two tokens whose codes are not divisible by 3), up to a state where the sweep lemma applies.
// Discipline: choose an origin right-mover; number the right-movers 1..a going LEFT from it (1 = origin).  At any
// time only the right-movers lo .. lo+K-1 may jump; lo never decreases ("retire").
// For every ring: the least K <= Kmax for which some origin works, and how many origins work for that K.
// usage: seqphase N Kmax maxstates [verbose]      stdin lines "p0,p1,... l0 l1 ..."
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
static int N;
struct St { signed char t[40]; };
static inline int Tg(const St &s, int q) { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } return s.t[r] + N * k; }
static inline void Ts(St &s, int q, int v) { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } s.t[r] = (signed char)(v - N * k); }
static int code(const St &s, int p) { int v = Tg(s, p), c = 0; for (int q = p + 1; q <= p + 3 * N; q++) if (Tg(s, q) < v) c++; return c; }
static bool sweepable(const St &s) {
    int c[40];
    for (int p = 0; p < N; p++) { c[p] = code(s, p); if (c[p] % 3) return false; }
    for (int p = 0; p < N; p++) if (c[p] == 0 && c[(p + 1) % N] == 0 && c[(p + 2) % N] == 0) return true;
    return false;
}
static int idx_of_home[40];   // index 1..a of the right-mover whose home is h, 0 for left-movers
static inline int home(int v) { int r = v % N; if (r < 0) r += N; return r; }
int main(int argc, char **argv) {
    N = atoi(argv[1]); int Kmax = atoi(argv[2]); size_t maxstates = (size_t)atoll(argv[3]); int verbose = argc > 4 ? atoi(argv[4]) : 0; int wall = argc > 5 ? atoi(argv[5]) : 0; int Kmin = argc > 6 ? atoi(argv[6]) : 1; int LAPS = argc > 7 ? atoi(argv[7]) : 1; int STRICT = argc > 8 ? atoi(argv[8]) : 0;   // 1: windows contain only active right-movers; retire only in normal order   // the window may go round the ring LAPS times   // 1: no window may contain a right-mover that has not started
    char line[8192]; long ring = 0;
    std::vector<int> hist(Kmax + 2, 0);
    while (fgets(line, sizeof line, stdin)) {
        int arr[64]; char *q = line; bool okp = true;
        for (int i = 0; i < N; i++) { char *e; arr[i] = (int)strtol(q, &e, 10); if (e == q) { okp = false; break; } q = e; if (*q == (char)44) q++; }
        if (!okp) continue;
        bool left[64]; for (int i = 0; i < N; i++) left[i] = false;
        while (true) { char *e; long v = strtol(q, &e, 10); if (e == q) break; left[v] = true; q = e; }
        St s0;
        for (int p = 0; p < N; p++) { int ev = arr[p] - p; if (ev < 0) ev += N; s0.t[p] = (signed char)(p + ev - (left[p] ? N : 0)); }
        std::vector<int> rpos; for (int p = 0; p < N; p++) if (!left[p]) rpos.push_back(p);
        int a = (int)rpos.size();
        int bestK = -1, nor = 0; bool limit = false;
        for (int K = Kmin; K <= Kmax && bestK < 0; K++) {
            for (int o = 0; o < a; o++) {
                for (int h = 0; h < N; h++) idx_of_home[h] = 0;
                for (int j = 0; j < a; j++) { int p = rpos[((o - j) % a + a) % a]; idx_of_home[home(s0.t[p])] = j + 1; }
                std::vector<St> states; std::vector<int> los;
                std::unordered_map<std::string, int> seen;
                auto key = [&](const St &s, int lo) { std::string k((const char *)s.t, N); k.push_back((char)lo); return k; };
                states.push_back(s0); los.push_back(1); seen[key(s0, 1)] = 0;
                bool found = false;
                for (size_t head = 0; head < states.size() && !found; head++) {
                    St s = states[head]; int lo = los[head];
                    if (sweepable(s)) { found = true; break; }
                    if (states.size() > maxstates) { limit = true; break; }
                    bool canret = true;
                    if (STRICT) { int jl = ((lo - 1) % a) + 1; int pl = -1; for (int p = 0; p < N; p++) if (idx_of_home[home(Tg(s, p))] == jl) { pl = p; break; }
                        for (int d = 1; d <= 9 && d < N && canret; d++) { int jj = idx_of_home[home(Tg(s, pl + d))]; if (jj && jj != jl) { int rel = ((jj - lo) % a + a) % a; if (rel < K) canret = false; } } }
                    if (canret && lo <= LAPS * a) { std::string k = key(s, lo + 1); if (!seen.count(k)) { seen[k] = 1; states.push_back(s); los.push_back(lo + 1); } }
                    for (int p = 0; p < N; p++) {
                        int v0 = Tg(s, p); int j = idx_of_home[home(v0)];
                        if (j == 0) continue;
                        if (LAPS == 1) { if (j < lo || j > lo + K - 1) continue; }
                        else { int rel = ((j - lo) % a + a) % a; if (rel >= K) continue; }
                        int v1 = Tg(s, p + 1), v2 = Tg(s, p + 2), v3 = Tg(s, p + 3);
                        if (wall) { int j1 = idx_of_home[home(v1)], j2 = idx_of_home[home(v2)], j3 = idx_of_home[home(v3)];
                                    if (j1 > lo + K - 1 || j2 > lo + K - 1 || j3 > lo + K - 1) continue; }
                        if (STRICT) { bool okw = true; int vv[3] = {v1, v2, v3};
                            for (int q = 0; q < 3 && okw; q++) { int jj = idx_of_home[home(vv[q])]; if (jj) { int rel = ((jj - lo) % a + a) % a; if (rel >= K) okw = false; } }
                            if (!okw) continue; }
                        int sm = (v1 < v0) + (v2 < v0) + (v3 < v0);
                        bool ok = false;
                        if (sm == 3) ok = true;
                        else if (sm == 2) { int jj = (v1 > v0) ? 1 : ((v2 > v0) ? 2 : 3); if (code(s, p) % 3 != 0 && code(s, p + jj) % 3 != 0) ok = true; }
                        if (!ok) continue;
                        St u = s; Ts(u, p, v1); Ts(u, p + 1, v2); Ts(u, p + 2, v3); Ts(u, p + 3, v0);
                        std::string k = key(u, lo);
                        if (seen.count(k)) continue;
                        seen[k] = 1; states.push_back(u); los.push_back(lo);
                    }
                }
                if (found) { if (bestK < 0) bestK = K; nor++; }
            }
        }
        ring++;
        if (bestK < 0) { hist[Kmax + 1]++; printf("ring %ld: NONE up to K=%d%s\n", ring, Kmax, limit ? " (limit hit)" : ""); }
        else { hist[bestK]++; if (verbose) printf("ring %ld: K=%d origins=%d of %d\n", ring, bestK, nor, a); }
        fflush(stdout);
    }
    printf("rings=%ld\n", ring);
    for (int K = 1; K <= Kmax; K++) printf("  least K = %d : %d\n", K, hist[K]);
    printf("  none : %d\n", hist[Kmax + 1]);
    return 0;
}
