// How many right jumps (perfect, or type (a) under the potential rule) are needed before the sweep lemma applies?
// Breadth-first search from the start state; a state is SWEEPABLE if all codes are divisible by 3 and three
// cyclically consecutive tokens have code 0.  Prints the least depth, the number of type (a) jumps on that path
// and the path, or NONE within the limits.
// usage: sweep_depth N maxdepth maxstates        stdin lines "p0,p1,... l0 l1 ..."
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
typedef unsigned long long u64;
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
static std::string key(const St &s) { return std::string((const char *)s.t, N); }
int main(int argc, char **argv) {
    N = atoi(argv[1]); int maxdepth = atoi(argv[2]); size_t maxstates = (size_t)atoll(argv[3]);
    int noPerfect = (argc > 4) ? atoi(argv[4]) : 0;   // 1: only jumps of type (a)
    char line[8192];
    while (fgets(line, sizeof line, stdin)) {
        int arr[64]; char *q = line; bool okp = true;
        for (int i = 0; i < N; i++) { char *e; arr[i] = (int)strtol(q, &e, 10); if (e == q) { okp = false; break; } q = e; if (*q == (char)44) q++; }
        if (!okp) continue;
        bool left[64]; for (int i = 0; i < N; i++) left[i] = false;
        while (true) { char *e; long v = strtol(q, &e, 10); if (e == q) break; left[v] = true; q = e; }
        St s0;
        for (int p = 0; p < N; p++) { int ev = arr[p] - p; if (ev < 0) ev += N; s0.t[p] = (signed char)(p + ev - (left[p] ? N : 0)); }
        std::vector<St> states; std::vector<int> parent, mv, depth;
        std::unordered_map<std::string, int> seen;
        states.push_back(s0); parent.push_back(-1); mv.push_back(-1); depth.push_back(0); seen[key(s0)] = 0;
        int found = -1;
        for (size_t head = 0; head < states.size() && found < 0; head++) {
            St s = states[head];
            if (sweepable(s)) { found = (int)head; break; }
            if (depth[head] >= maxdepth || states.size() > maxstates) continue;
            for (int p = 0; p < N; p++) {
                int v0 = Tg(s, p), v1 = Tg(s, p + 1), v2 = Tg(s, p + 2), v3 = Tg(s, p + 3);
                int sm = (v1 < v0) + (v2 < v0) + (v3 < v0);
                bool ok = false; int ty = 0;
                if (sm == 3) ok = !noPerfect;
                else if (sm == 2) {
                    int j = (v1 > v0) ? 1 : ((v2 > v0) ? 2 : 3);
                    if (code(s, p) % 3 != 0 && code(s, p + j) % 3 != 0) { ok = true; ty = 1; }
                }
                if (!ok) continue;
                St u = s;
                Ts(u, p, v1); Ts(u, p + 1, v2); Ts(u, p + 2, v3); Ts(u, p + 3, v0);
                std::string k = key(u);
                if (seen.count(k)) continue;
                seen[k] = (int)states.size();
                states.push_back(u); parent.push_back((int)head); mv.push_back(p + 1000 * ty); depth.push_back(depth[head] + 1);
            }
        }
        if (found < 0) { printf("NONE (states %zu)\n", states.size()); fflush(stdout); continue; }
        std::vector<int> path; int na = 0;
        for (int x = found; parent[x] >= 0; x = parent[x]) { path.push_back(mv[x]); if (mv[x] >= 1000) na++; }
        printf("depth=%d typeA=%d path:", depth[found], na);
        for (int i = (int)path.size() - 1; i >= 0; i--) printf(" %d%s", path[i] % 1000, path[i] >= 1000 ? "*" : "");
        printf("\n"); fflush(stdout);
    }
    return 0;
}
