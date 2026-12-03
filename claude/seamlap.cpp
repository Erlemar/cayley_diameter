// One lap in the moving frame with an unlimited store and with moves across the seam (ring level).
//
// Ring: right-movers 0..a-1 going right, need nu_i = h_i, gap gam_i (left-movers after i).  Origin o: the
// right-movers are handled in the order o, o-1, ..., o+1.  W = o+1 is handled last.
// Window of K right-movers; tokens: L, active right-mover (need, rank), stone (a finished right-mover that stands
// inside the list).  Moves:
//   ADD      next right-mover with its gap plus 0, 3 or 6 left-movers from the store
//   JUMP     perfect (left-movers, newer right-movers, stones that are newer) or type (a) (exactly one older
//            right-mover, both needy; both needs - 1).  With SEAM = 1 the right-mover W stands as an inactive
//            token at the right end of the list, followed by its own gap; active right-movers may jump over it
//            (type (a)) and then become stones.  Nothing jumps beyond the gap of W.
//   STORE    three left-movers together are taken out
//   RETIRE   the rightmost active right-mover if it is the oldest active one, with need 0 and at most two
//            left-movers behind it; or the two rightmost if the left one is the oldest (both need 0)
// When W enters at the end it has the need left by the jumps over it, and its gap holds the stones.
// Success: every need 0.
// usage: seamlap a K seam maxstates [verbose]      stdin: lines "h0 g0 h1 g1 ..."
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <algorithm>
static int A, KWIN = 3, SEAM = 1;
struct Ring { std::vector<int> nu, gam; };
// token: 0 = L; active: 1 + nu + 3 * rank (rank 1..30, larger = newer); stone: 100 + rank; ghost W: 200 + nu
typedef std::vector<unsigned char> Lst;
static inline bool isL(unsigned char t) { return t == 0; }
static inline bool isAct(unsigned char t) { return t >= 1 && t < 100; }
static inline bool isStone(unsigned char t) { return t >= 100 && t < 200; }
static inline bool isGhost(unsigned char t) { return t >= 200; }
static inline int anu(unsigned char t) { return (t - 1) % 3; }
static inline int ark(unsigned char t) { return (t - 1) / 3; }
struct ST { int nread; Lst lst; Lst ghost; unsigned char frozen; };   // ghost: saved region (W ...) once frozen
static std::string keyof(const ST &s) {
    std::string k; k.push_back((char)s.nread); k.push_back((char)s.frozen);
    k.append((const char *)s.lst.data(), s.lst.size()); k.push_back((char)255); k.append((const char *)s.ghost.data(), s.ghost.size());
    return k;
}
static bool lap(const Ring &r, int o, size_t maxstates) {
    auto car_of = [&](int k) { return ((o - k) % A + A) % A; };
    int W = car_of(A - 1);
    std::vector<ST> stack; std::unordered_set<std::string> seen;
    ST s0; s0.nread = 0; s0.frozen = SEAM ? 0 : 1;
    if (SEAM) { s0.lst.push_back((unsigned char)(200 + r.nu[W])); for (int j = 0; j < r.gam[W]; j++) s0.lst.push_back(0); }
    else { s0.ghost.push_back((unsigned char)(200 + r.nu[W])); for (int j = 0; j < r.gam[W]; j++) s0.ghost.push_back(0); }
    stack.push_back(s0); seen.insert(keyof(s0));
    while (!stack.empty()) {
        ST s = stack.back(); stack.pop_back();
        if (seen.size() > maxstates) return false;
        // success
        if (s.nread == A) { bool z = true; for (unsigned char t : s.lst) if (isAct(t) && anu(t)) z = false; if (z) return true; }
        std::vector<int> pos; for (size_t i = 0; i < s.lst.size(); i++) if (isAct(s.lst[i])) pos.push_back((int)i);
        int nact = (int)pos.size();
        auto push = [&](ST &t) {
            // runs of six or more left-movers: drop three (unlimited store anyway)
            Lst n; int run = 0;
            for (size_t i = 0; i <= t.lst.size(); i++) { if (i < t.lst.size() && t.lst[i] == 0) { run++; continue; } while (run >= 6) run -= 3; for (int j = 0; j < run; j++) n.push_back(0); run = 0; if (i < t.lst.size()) n.push_back(t.lst[i]); }
            t.lst.swap(n);
            std::string k = keyof(t); if (seen.insert(k).second) stack.push_back(t);
        };
        // ADD
        if (nact < KWIN && s.nread < A) {
            if (s.nread < A - 1) {
                int c = car_of(s.nread);
                for (int j = 0; j <= 2; j++) {
                    ST t = s; Lst n; n.push_back((unsigned char)(1 + r.nu[c] + 3 * (s.nread + 1)));
                    for (int q = 0; q < r.gam[c] + 3 * j; q++) n.push_back(0);
                    n.insert(n.end(), t.lst.begin(), t.lst.end()); t.lst.swap(n); t.nread++;
                    push(t);
                }
            } else if (s.frozen) {
                // W enters: its need and its gap come from the saved region (ghost[0] is W)
                for (int j = 0; j <= 2; j++) {
                    ST t = s; Lst n; int nuW = s.ghost[0] - 200;
                    n.push_back((unsigned char)(1 + nuW + 3 * A));
                    // extra left-movers from the store go right behind W
                    for (int q = 0; q < 3 * j; q++) n.push_back(0);
                    for (size_t q = 1; q < s.ghost.size(); q++) n.push_back(s.ghost[q]);
                    n.insert(n.end(), t.lst.begin(), t.lst.end()); t.lst.swap(n); t.nread++; t.ghost.clear();
                    push(t);
                }
            }
        }
        // JUMP
        for (size_t p = 0; p + 3 < s.lst.size(); p++) {
            unsigned char x = s.lst[p]; if (!isAct(x)) continue;
            int larger = 0, which = -1; bool bad = false;
            for (int i = 1; i <= 3; i++) {
                unsigned char u = s.lst[p + i];
                if (isL(u)) continue;
                if (isGhost(u)) { larger++; which = i; continue; }
                if (isStone(u)) { if ((u - 100) < ark(x)) bad = true; continue; }       // an older stone cannot be passed
                if (ark(u) < ark(x)) { larger++; which = i; }
            }
            if (bad || larger >= 2) continue;
            ST t = s; unsigned char w[4]; for (int i = 1; i <= 3; i++) w[i] = s.lst[p + i]; unsigned char jx = x;
            bool overghost = false;
            if (larger == 1) {
                unsigned char u = w[which];
                if (anu(x) == 0) continue;
                if (isGhost(u)) { if (u - 200 == 0) continue; w[which] = (unsigned char)(u - 1); overghost = true; }
                else { if (anu(u) == 0) continue; w[which] = (unsigned char)(u - 1); }
                jx = (unsigned char)(x - 1);
            }
            if (overghost) { if (anu(jx) != 0) continue; jx = (unsigned char)(100 + ark(x)); }     // becomes a stone, must be finished
            t.lst[p] = w[1]; t.lst[p + 1] = w[2]; t.lst[p + 2] = w[3]; t.lst[p + 3] = jx;
            push(t);
        }
        // STORE
        { size_t i = 0; while (i < s.lst.size()) { if (s.lst[i]) { i++; continue; } size_t j = i; while (j < s.lst.size() && s.lst[j] == 0) j++; if (j - i >= 3) { ST t = s; t.lst.erase(t.lst.begin() + i, t.lst.begin() + i + 3); push(t); } i = j; } }
        // RETIRE
        if (nact > 0) {
            int oldest = 1000, second = 1000;
            for (int i : pos) { int rk = ark(s.lst[i]); if (rk < oldest) { second = oldest; oldest = rk; } else if (rk < second) second = rk; }
            int last = pos[nact - 1];
            // what stands to the right of the retiring right-mover: left-movers, then either the end of the list
            // or the ghost region (which is then frozen)
            auto cut = [&](ST &t, int at, bool &okc) {
                // tokens after `at`: count left-movers up to the next non-L token
                size_t q = at + 1; int room = 0; while (q < t.lst.size() && t.lst[q] == 0) { room++; q++; }
                if (room > 2) { okc = false; return; }
                if (q < t.lst.size()) {
                    if (!isGhost(t.lst[q]) || t.frozen) { okc = false; return; }
                    // freeze the ghost region: everything from the ghost on
                    t.ghost.assign(t.lst.begin() + q, t.lst.end()); t.frozen = 1;
                }
                t.lst.resize(at);
            };
            if (ark(s.lst[last]) == oldest && anu(s.lst[last]) == 0) { ST t = s; bool okc = true; cut(t, last, okc); if (okc) push(t); }
            if (nact >= 2) {
                int x = pos[nact - 2];
                if (ark(s.lst[x]) == oldest && ark(s.lst[last]) == second && anu(s.lst[x]) == 0 && anu(s.lst[last]) == 0) {
                    // only left-movers between x and last
                    bool clean = true; int between = 0; for (int q = x + 1; q < last; q++) { if (s.lst[q]) clean = false; else between++; }
                    if (clean && between <= 2) { ST t = s; bool okc = true; cut(t, last, okc); if (okc) { t.lst.resize(x); push(t); } }
                }
            }
        }
        // if no active right-mover is left before the ghost and none can reach it any more, freeze it as well
        if (!s.frozen && nact == 0 && s.nread > 0) {
            // the ghost is the first non-L token
            size_t q = 0; while (q < s.lst.size() && s.lst[q] == 0) q++;
            if (q < s.lst.size() && isGhost(s.lst[q])) { ST t = s; t.ghost.assign(t.lst.begin() + q, t.lst.end()); t.frozen = 1; t.lst.resize(q); push(t); }
        }
    }
    return false;
}
int main(int argc, char **argv) {
    A = atoi(argv[1]); KWIN = atoi(argv[2]); SEAM = atoi(argv[3]); size_t maxstates = (size_t)atoll(argv[4]); int verbose = argc > 5 ? atoi(argv[5]) : 0;
    char line[8192]; long ring = 0; std::vector<long> hist(A + 1, 0);
    while (fgets(line, sizeof line, stdin)) {
        std::vector<int> v; char *q = line; while (true) { char *e; long x = strtol(q, &e, 10); if (e == q) break; v.push_back((int)x); q = e; }
        if ((int)v.size() != 2 * A) continue;
        Ring r; r.nu.resize(A); r.gam.resize(A);
        for (int i = 0; i < A; i++) { r.nu[i] = v[2 * i]; r.gam[i] = v[2 * i + 1]; }
        ring++;
        int cnt = 0; std::string bad;
        for (int o = 0; o < A; o++) { if (lap(r, o, maxstates)) cnt++; else bad += " " + std::to_string(o); }
        hist[cnt]++;
        if (verbose && cnt < A) { printf("ring %ld: %d of %d origins; failing:%s  ::", ring, cnt, A, bad.c_str()); for (int i = 0; i < A; i++) printf(" %d;%d", r.nu[i], r.gam[i]); printf("\n"); }
        fflush(stdout);
    }
    printf("rings=%ld  (K=%d, seam moves %d)\n  good origins -> rings:", ring, KWIN, SEAM);
    for (int k = 0; k <= A; k++) if (hist[k]) printf(" %d:%ld", k, hist[k]);
    printf("\n");
    return 0;
}
