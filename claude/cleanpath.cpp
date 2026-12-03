// segcost: exact cost of a segment of the one-lap problem (thin remainder with codes T - h), read on a line.
//
// A line is: the tokens of the letters of a word u (letter (h; g) = a right-mover with code T - h followed by its g
// left-movers; the word is given in reading order, so the first letter stands rightmost), and on the right of them
// k finished left-movers (the clean state S_k).  Nothing stands on the right of these k left-movers (a wall).
// Every right-mover has to pass its (T - h) nearest left-movers.  M(k, u) = least number of jumps (a token over the
// next three, to the right or to the left) that lower the number of inversions by 3 or 1 and sort the line.
// The segment is GOOD when 3 M <= CR |u|  (CR = 4: four thirds of a move for each letter).
//
// modes:
//   segcost line "r0,r1,..." [tmax]      least number of monotone moves that sort a line given by target ranks
//   segcost one K HP FLAG word            least number of moves (word = digits (h-1)*3+g in reading order)
//   segcost tree DEPTH [BLOCKFREE=1] [ALPHA=63] [CRNUM=4] [CRDEN=3]
//        from each clean state: the tree of words none of whose prefixes is good; reports whether it is finite
//        within DEPTH, and the good words at its leaves.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <map>
typedef unsigned long long u64;
static int TT = 4, BLOCKFREE = 1, ALPHA = 63, CRNUM = 4, CRDEN = 3;
struct Line { int m; int rk[40]; int ty[40]; };
// build the line for start state k and a word; returns false if a right-mover does not find its left-movers
static bool build_line(int k, const std::vector<int> &word, Line &ln) {
    std::vector<double> key; std::vector<int> ty;          // left to right
    for (int i = 0; i < k; i++) { key.push_back(1000.0 + i); ty.push_back(1); }
    double lo = 0.0;
    for (size_t j = 0; j < word.size(); j++) {
        int h = word[j] / 3 + 1, g = word[j] % 3, code = TT - h;
        // left-movers in target order: the own ones first, then the existing ones by key
        std::vector<double> lk; lo -= 100.0;
        for (int i = 0; i < g; i++) lk.push_back(lo + i);
        std::vector<double> ex; for (size_t i = 0; i < key.size(); i++) if (ty[i]) ex.push_back(key[i]);
        std::sort(ex.begin(), ex.end()); for (double x : ex) lk.push_back(x);
        if (code > (int)lk.size()) return false;
        double rkey;
        if (code == 0) rkey = lo - 1.0;
        else { double a = lk[code - 1]; double b = 1e18; for (size_t i = 0; i < key.size(); i++) if (key[i] > a && key[i] < b) b = key[i]; for (int i = 0; i < g; i++) if (lo + i > a && lo + i < b) b = lo + i; rkey = (b > 1e17) ? a + 0.5 : (a + b) / 2.0; }
        std::vector<double> nk; std::vector<int> nt;
        nk.push_back(rkey); nt.push_back(0);
        for (int i = 0; i < g; i++) { nk.push_back(lo + i); nt.push_back(1); }
        for (size_t i = 0; i < key.size(); i++) { nk.push_back(key[i]); nt.push_back(ty[i]); }
        key.swap(nk); ty.swap(nt);
    }
    ln.m = (int)key.size(); if (ln.m > 40) return false;
    for (int i = 0; i < ln.m; i++) { int r = 0; for (int j = 0; j < ln.m; j++) if (key[j] < key[i]) r++; ln.rk[i] = r; ln.ty[i] = ty[i]; }
    return true;
}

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
