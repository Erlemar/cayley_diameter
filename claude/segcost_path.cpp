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
struct Solver {
    int m; std::unordered_map<std::string, int> failed; long long nodes; long long maxnodes; bool limit;
    std::vector<int> path;
    static int inversions(const int *a, int m) { int inv = 0; for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) if (a[i] > a[j]) inv++; return inv; }
    bool dfs(int *a, int inv, int rem) {
        if (inv == 0) return true;
        // lower bound: every move removes at most 3 inversions, and changes the parity
        int need = (inv + 2) / 3; if ((need ^ inv) & 1) need++;
        if (need > rem) return false;
        if (++nodes > maxnodes) { limit = true; return false; }
        std::string key((const char *)0, 0); key.resize(m); for (int i = 0; i < m; i++) key[i] = (char)a[i];
        auto it = failed.find(key); if (it != failed.end() && it->second >= rem) return false;
        // moves with -3 first
        for (int pass = 0; pass < 2; pass++) {
            int want = pass == 0 ? -3 : -1;
            if (pass == 1 && (inv - 1 + 2) / 3 > rem - 1) break;
            for (int p = 0; p + 3 < m; p++) {
                { int dl = 0; for (int i = 1; i <= 3; i++) dl += (a[p + i] < a[p]) ? -1 : 1;
                  if (dl == want) { int t = a[p]; a[p] = a[p + 1]; a[p + 1] = a[p + 2]; a[p + 2] = a[p + 3]; a[p + 3] = t;
                      path.push_back(2 * p); if (dfs(a, inv + dl, rem - 1)) return true; path.pop_back();
                      t = a[p + 3]; a[p + 3] = a[p + 2]; a[p + 2] = a[p + 1]; a[p + 1] = a[p]; a[p] = t; if (limit) return false; } }
                { int dl = 0; for (int i = 0; i <= 2; i++) dl += (a[p + i] > a[p + 3]) ? -1 : 1;
                  if (dl == want) { int t = a[p + 3]; a[p + 3] = a[p + 2]; a[p + 2] = a[p + 1]; a[p + 1] = a[p]; a[p] = t;
                      path.push_back(2 * p + 1); if (dfs(a, inv + dl, rem - 1)) return true; path.pop_back();
                      t = a[p]; a[p] = a[p + 1]; a[p + 1] = a[p + 2]; a[p + 2] = a[p + 3]; a[p + 3] = t; if (limit) return false; } }
            }
        }
        failed[key] = rem;
        return false;
    }
    // least number of moves, searched up to tmax; -1 if none within tmax, -2 on node limit
    int solve(const Line &ln, int tmax, long long mx) {
        m = ln.m; int a[40]; memcpy(a, ln.rk, sizeof(int) * m); int inv = inversions(a, m);
        if (inv == 0) return 0;
        int t0 = (inv + 2) / 3; if ((t0 ^ inv) & 1) t0++;
        failed.clear(); nodes = 0; maxnodes = mx; limit = false;
        for (int T = t0; T <= tmax; T += 2) { path.clear(); if (dfs(a, inv, T)) return T; if (limit) return -2; }
        return -1;
    }
};
static bool tight(int hp, int flag, int l) {
    int h = l / 3 + 1, g = l % 3;
    if (hp && !(g <= hp && hp <= g + h)) return false;
    if (BLOCKFREE && flag && g == 0 && hp == h) return false;
    if (!((ALPHA >> l) & 1)) return false;
    return true;
}
static std::string wordstr(const std::vector<int> &w) { std::string s; for (int l : w) { char b[8]; snprintf(b, sizeof b, "%d;%d ", l / 3 + 1, l % 3); s += b; } return s; }
int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: segcost one K HP FLAG word | segcost tree DEPTH [BLOCKFREE] [ALPHA] [CRNUM] [CRDEN]%c", 10); return 1; }
    std::string mode = argv[1];
    if (getenv("SEG_T")) TT = atoi(getenv("SEG_T"));      // width of the remainder (codes T - h)
    Solver S;
    if (mode == "one") {
        int k = atoi(argv[2]), hp = atoi(argv[3]), flag = atoi(argv[4]); std::vector<int> w; for (const char *p = argv[5]; *p; p++) w.push_back(*p - '0');
        int h0 = hp, f0 = flag; bool ok = true;
        for (size_t j = 0; j < w.size(); j++) { int h = w[j] / 3 + 1, g = w[j] % 3; if (!tight(h0, f0, w[j])) ok = false; f0 = (h0 && g == 0 && h0 == h) ? 1 : 0; h0 = h; }
        Line ln; if (!build_line(k, w, ln)) { printf("the line cannot be built%c", 10); return 0; }
        int inv = Solver::inversions(ln.rk, ln.m);
        int M = S.solve(ln, 60, 2000000000LL);
        printf("start %d left-movers, word %s: tight %d, tokens %d, crossings %d, least number of moves %d, good at %d/%d: %s (nodes %lld)%c", k, wordstr(w).c_str(), ok ? 1 : 0, ln.m, inv, M, CRNUM, CRDEN, (M >= 0 && CRDEN * M <= CRNUM * (int)w.size()) ? "yes" : "no", S.nodes, 10);
        printf("line (R = right-mover, l = left-mover, with target ranks):"); for (int i = 0; i < ln.m; i++) printf(" %c%d", ln.ty[i] ? 108 : 82, ln.rk[i]); printf("%c", 10);
        if (M > 0) { int a[40]; memcpy(a, ln.rk, sizeof(int) * ln.m); int ty[40]; memcpy(ty, ln.ty, sizeof(int) * ln.m);
            for (int mv : S.path) { int p = mv / 2;
                if (mv % 2 == 0) { int t = a[p], tt = ty[p]; for (int i = 0; i < 3; i++) { a[p + i] = a[p + i + 1]; ty[p + i] = ty[p + i + 1]; } a[p + 3] = t; ty[p + 3] = tt; printf("  %c%d right:", tt ? 108 : 82, t); }
                else { int t = a[p + 3], tt = ty[p + 3]; for (int i = 3; i >= 1; i--) { a[p + i] = a[p + i - 1]; ty[p + i] = ty[p + i - 1]; } a[p] = t; ty[p] = tt; printf("  %c%d left: ", tt ? 108 : 82, t); }
                for (int i = 0; i < ln.m; i++) printf(" %c%d", ty[i] ? 108 : 82, a[i]); printf("%c", 10); } }
        return 0;
    }
    if (mode == "line") {      // segcost line "r0,r1,..." [tmax]: least number of monotone moves that sort the given line
        Line ln; ln.m = 0; for (const char *p = argv[2]; *p; ) { ln.rk[ln.m] = atoi(p); ln.ty[ln.m] = 0; ln.m++; while (*p && *p != ',') p++; if (*p == ',') p++; }
        int tmax = argc > 3 ? atoi(argv[3]) : 60;
        int M = S.solve(ln, tmax, 4000000000LL);
        printf("M=%d tokens=%d crossings=%d nodes=%lld%c", M, ln.m, Solver::inversions(ln.rk, ln.m), S.nodes, 10);
        if (M >= 0 && getenv("SEG_PATH")) { printf("path"); for (int x : S.path) printf(" %d", x); printf("%c", 10); }      // 2 p + dir: dir 0 = the token at p jumps right, 1 = the token at p + 3 jumps left
        return 0;
    }
    if (mode == "tree") {
        int DEPTH = atoi(argv[2]); if (argc > 3) BLOCKFREE = atoi(argv[3]); if (argc > 4) ALPHA = atoi(argv[4]); if (argc > 5) CRNUM = atoi(argv[5]); if (argc > 6) CRDEN = atoi(argv[6]);
        // clean states: (k, hp, flag): after a letter of need h the state has T - h left-movers
        struct Root { int k, hp, flag; };
        std::vector<Root> roots; roots.push_back({TT - 1, 1, 0}); roots.push_back({TT - 2, 2, 0}); if (BLOCKFREE) { roots.push_back({TT - 1, 1, 1}); roots.push_back({TT - 2, 2, 1}); }
        printf("segments at %d/%d moves for each letter, depth limit %d, BLOCKFREE=%d, ALPHA=%d%c", CRNUM, CRDEN, DEPTH, BLOCKFREE, ALPHA, 10);
        for (auto &rt : roots) {
            long long nodesTree = 0, goodLeaves = 0, openLeaves = 0, limits = 0; int maxdepth = 0; std::map<int, long long> profitHist; std::map<int, long long> lenHist;
            std::vector<std::string> opens; std::vector<std::pair<std::string, int> > longgood;
            // depth first over words
            struct Fr { std::vector<int> w; int hp, flag; };
            std::vector<Fr> st; st.push_back({std::vector<int>(), rt.hp, rt.flag});
            while (!st.empty()) {
                Fr fr = st.back(); st.pop_back(); nodesTree++;
                for (int l = 0; l < 6; l++) {
                    if (!tight(fr.hp, fr.flag, l)) continue;
                    std::vector<int> w = fr.w; w.push_back(l); int h = l / 3 + 1, g = l % 3;
                    int nflag = (fr.hp && g == 0 && fr.hp == h) ? 1 : 0;
                    Line ln; bool built = build_line(rt.k, w, ln);
                    int tmax = (CRNUM * (int)w.size()) / CRDEN; int M = -1;
                    if (built) M = S.solve(ln, tmax, 400000000LL);
                    if (M == -2) limits++;
                    if (M >= 0) { goodLeaves++; profitHist[CRNUM * (int)w.size() - CRDEN * M]++; lenHist[(int)w.size()]++; if ((int)w.size() > maxdepth) maxdepth = (int)w.size(); if ((int)w.size() >= DEPTH - 1 && longgood.size() < 6) longgood.push_back(std::make_pair(wordstr(w), M)); continue; }
                    if ((int)w.size() >= DEPTH) { openLeaves++; if (opens.size() < 12) opens.push_back(wordstr(w)); continue; }
                    st.push_back({w, h, nflag});
                }
            }
            printf("clean state with %d left-movers, last need %d, block flag %d: inner nodes %lld, good words (leaves) %lld, longest %d, words of length %d without a good prefix: %lld, node limits %lld%c", rt.k, rt.hp, rt.flag, nodesTree, goodLeaves, maxdepth, DEPTH, openLeaves, limits, 10);
            printf("   good words by length:"); for (auto &e : lenHist) printf(" %d: %lld", e.first, e.second); printf("%c   by profit (units):", 10); for (auto &e : profitHist) printf(" %d: %lld", e.first, e.second); printf("%c", 10);
            for (auto &s : opens) printf("   open: %s%c", s.c_str(), 10);
            for (auto &e : longgood) printf("   long good word: %s (%d moves)%c", e.first.c_str(), e.second, 10);
            fflush(stdout);
        }
        return 0;
    }
    return 1;
}
