"""Builds cleanpath.cpp from segcost.cpp: the same lines, but the search may be restricted to words that return to
a CLEAN arrangement (no two tokens of the same type out of order) at least every G moves.
usage of the binary: cleanpath K HP word [Gmax=6] [nodes]   prints the exact least number of moves and the least
number under the restriction for G = 1..Gmax, and for the smallest G that reaches the optimum the clean states
passed (progress of every right-mover)."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "segcost.cpp", encoding="utf-8").read()
i0 = s.index("struct Solver {"); i1 = s.index("static bool tight(")
head = s[:i0]
solver = r'''
static int TYR[48];          // type of the token with a given target rank (0 right-mover, 1 left-mover)
static bool is_clean(const int *a, int m) { int lr = -1, ll = -1; for (int i = 0; i < m; i++) { if (TYR[a[i]] == 0) { if (a[i] < lr) return false; lr = a[i]; } else { if (a[i] < ll) return false; ll = a[i]; } } return true; }
struct Solver {
    int m, G; std::unordered_map<std::string, int> failed; long long nodes; long long maxnodes; bool limit;
    std::vector<int> path;
    static int inversions(const int *a, int m) { int inv = 0; for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) if (a[i] > a[j]) inv++; return inv; }
    // t = moves made since the last clean arrangement (0 at a clean one); G = 0 means no restriction
    bool dfs(int *a, int inv, int rem, int t) {
        if (inv == 0) return true;
        int need = (inv + 2) / 3; if ((need ^ inv) & 1) need++;
        if (need > rem) return false;
        if (++nodes > maxnodes) { limit = true; return false; }
        std::string key((const char *)0, 0); key.resize(m + 1); for (int i = 0; i < m; i++) key[i] = (char)a[i]; key[m] = (char)t;
        auto it = failed.find(key); if (it != failed.end() && it->second >= rem) return false;
        for (int pass = 0; pass < 2; pass++) {
            int want = pass == 0 ? -3 : -1;
            if (pass == 1 && (inv - 1 + 2) / 3 > rem - 1) break;
            for (int p = 0; p + 3 < m; p++) {
                for (int dir = 0; dir < 2; dir++) {
                    int dl = 0;
                    if (dir == 0) { for (int i = 1; i <= 3; i++) dl += (a[p + i] < a[p]) ? -1 : 1; } else { for (int i = 0; i <= 2; i++) dl += (a[p + i] > a[p + 3]) ? -1 : 1; }
                    if (dl != want) continue;
                    if (dir == 0) { int x = a[p]; a[p] = a[p + 1]; a[p + 1] = a[p + 2]; a[p + 2] = a[p + 3]; a[p + 3] = x; }
                    else { int x = a[p + 3]; a[p + 3] = a[p + 2]; a[p + 2] = a[p + 1]; a[p + 1] = a[p]; a[p] = x; }
                    int nt = 0; bool ok = true;
                    if (G > 0) { if (is_clean(a, m)) nt = 0; else { nt = t + 1; if (nt >= G) ok = false; } }
                    if (ok) { path.push_back(2 * p + dir); if (dfs(a, inv + dl, rem - 1, nt)) return true; path.pop_back(); }
                    if (dir == 0) { int x = a[p + 3]; a[p + 3] = a[p + 2]; a[p + 2] = a[p + 1]; a[p + 1] = a[p]; a[p] = x; }
                    else { int x = a[p]; a[p] = a[p + 1]; a[p + 1] = a[p + 2]; a[p + 2] = a[p + 3]; a[p + 3] = x; }
                    if (limit) return false;
                }
            }
        }
        failed[key] = rem;
        return false;
    }
    int solve(const Line &ln, int tmax, long long mx, int g) {
        m = ln.m; G = g; int a[40]; memcpy(a, ln.rk, sizeof(int) * m); int inv = inversions(a, m);
        if (inv == 0) return 0;
        int t0 = (inv + 2) / 3; if ((t0 ^ inv) & 1) t0++;
        failed.clear(); nodes = 0; maxnodes = mx; limit = false;
        for (int T = t0; T <= tmax; T += 2) { path.clear(); if (dfs(a, inv, T, 0)) return T; if (limit) return -2; }
        return -1;
    }
};
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: cleanpath K HP word [Gmax=6] [nodes]%c", 10); return 1; }
    if (getenv("SEG_T")) TT = atoi(getenv("SEG_T"));
    int K = atoi(argv[1]); std::vector<int> word; for (const char *c = argv[3]; *c; c++) word.push_back(*c - '0');
    int Gmax = argc > 4 ? atoi(argv[4]) : 6; long long mx = argc > 5 ? atoll(argv[5]) : 400000000LL;
    Line ln; if (!build_line(K, word, ln)) { printf("the line cannot be built%c", 10); return 0; }
    for (int i = 0; i < ln.m; i++) TYR[ln.rk[i]] = ln.ty[i];
    Solver sv; int tmax = 4 * (int)word.size() + 12;
    int ex = sv.solve(ln, tmax, mx, 0);
    printf("word %s letters %d tokens %d exact %d (nodes %lld);", argv[3], (int)word.size(), ln.m, ex, sv.nodes);
    if (ex < 0) { printf("%c", 10); return 0; }
    int firstG = -1; std::vector<int> bestpath;
    // G = gadget length: at most G moves between two clean arrangements
    for (int g = 2; g <= Gmax + 1; g++) { int r = sv.solve(ln, tmax, mx, g); printf(" gadgets<=%d: %d", g - 1, r); if (r == ex && firstG < 0) { firstG = g; bestpath = sv.path; } fflush(stdout); if (r == ex) break; }
    printf("%c", 10);
    if (firstG > 0 && getenv("CLEAN_SHOW")) {
        int a[40]; memcpy(a, ln.rk, sizeof(int) * ln.m); int m = ln.m; int since = 0;
        // start places of the right-movers
        int nR = 0; int startpos[48];
        { int cl = 0; for (int i = 0; i < m; i++) { if (TYR[a[i]] == 1) cl++; else startpos[a[i]] = cl; } }
        auto show = [&](int moves) { printf("  after %2d moves (gadget of %d): progress of the right-movers, left to right:", moves, since); int cl = 0; for (int i = 0; i < m; i++) { if (TYR[a[i]] == 1) cl++; else printf(" %d", cl - startpos[a[i]]); } printf("%c", 10); };
        (void)nR; show(0);
        for (size_t k = 0; k < bestpath.size(); k++) { int p = bestpath[k] / 2, dir = bestpath[k] % 2;
            if (dir == 0) { int x = a[p]; a[p] = a[p + 1]; a[p + 1] = a[p + 2]; a[p + 2] = a[p + 3]; a[p + 3] = x; } else { int x = a[p + 3]; a[p + 3] = a[p + 2]; a[p + 2] = a[p + 1]; a[p + 1] = a[p]; a[p] = x; }
            since++; if (is_clean(a, m)) { show((int)k + 1); since = 0; } }
    }
    return 0;
}
'''
open(W + "cleanpath.cpp", "w", encoding="utf-8").write(head + solver)
print("written")
