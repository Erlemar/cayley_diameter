// L laps in the moving frame as one pipeline search (large codes).
//
// Model as in laps.cpp: window of K right-movers per lap, owed returns may be carried over (flag f).  A right-mover
// that leaves the window of lap j enters the window of lap j+1 at once with the gap it got; it leaves the last
// lap only with need 0.  Seams: when lap j ends, the left-movers left behind by its last right-movers stand in
// front of the first right-mover of the ring; their number t_j (0..5) is guessed when that right-mover enters
// lap j+1 and checked when lap j ends.
// Success: every need is 0 and three left-movers stand together somewhere (or a triple was dropped).
//
// usage: lapsL a L maxstates [verbose] [K=3] [maxdefer=0] [maxseam=5]     stdin: lines "h0 g0 h1 g1 ..."
// For every ring: the number of origins from which L laps are enough.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <algorithm>
static int A, KWIN = 3, NL = 2, MAXSEAM = 5;
struct Ring { std::vector<int> nu, gam; };
typedef std::vector<unsigned char> Lst;
static inline int tnu(unsigned char t) { return (t - 1) % 3; }
static inline int trank(unsigned char t) { return (t - 1) / 3; }
static bool capl(Lst &l) {
    bool dropped = false; Lst n; int run = 0;
    for (size_t i = 0; i <= l.size(); i++) {
        if (i < l.size() && l[i] == 0) { run++; continue; }
        while (run >= 6) { run -= 3; dropped = true; }
        for (int j = 0; j < run; j++) n.push_back(0);
        run = 0;
        if (i < l.size()) n.push_back(l[i]);
    }
    l.swap(n); return dropped;
}
static inline bool older(int nw, unsigned char x, unsigned char y) { int dx = ((nw - trank(x)) % 32 + 32) % 32, dy = ((nw - trank(y)) % 32 + 32) % 32; return dx > dy; }
static void jumps(const Lst &l, int nw, std::vector<Lst> &out) {
    for (size_t p = 0; p + 3 < l.size(); p++) {
        unsigned char x = l[p]; if (!x) continue;
        int larger = 0, which = -1;
        for (int i = 1; i <= 3; i++) { unsigned char u = l[p + i]; if (u && older(nw, u, x)) { larger++; which = i; } }
        if (larger >= 2) continue;
        unsigned char w1 = l[p + 1], w2 = l[p + 2], w3 = l[p + 3], jx = x;
        if (larger == 1) {
            unsigned char u = l[p + which];
            if (tnu(x) == 0 || tnu(u) == 0) continue;
            unsigned char u2 = (unsigned char)(u - 1); jx = (unsigned char)(x - 1);
            if (which == 1) w1 = u2; else if (which == 2) w2 = u2; else w3 = u2;
        }
        Lst t = l; t[p] = w1; t[p + 1] = w2; t[p + 2] = w3; t[p + 3] = jx;
        out.push_back(t);
    }
}
struct ST { int n[4]; Lst l[4]; unsigned char lf[4]; unsigned char pk; };
static std::string keyof(const ST &s) {
    std::string k; k.push_back((char)s.pk);
    for (int j = 0; j < NL; j++) { k.push_back((char)(s.n[j] & 127)); k.push_back((char)(s.n[j] >> 7)); k.push_back((char)s.lf[j]); k.append((const char *)s.l[j].data(), s.l[j].size()); k.push_back((char)255); }
    return k;
}
static bool run(const Ring &r, int o, size_t maxstates, const int *seam) {
    auto car_of = [&](int k) { return ((o - k) % A + A) % A; };
    std::vector<ST> stack; std::unordered_set<std::string> seen;
    ST s0; for (int j = 0; j < 4; j++) { s0.n[j] = 0; s0.lf[j] = 0; } s0.pk = 0;
    stack.push_back(s0); seen.insert(keyof(s0));
    while (!stack.empty()) {
        ST s = stack.back(); stack.pop_back();
        if (seen.size() > maxstates) return false;
        std::vector<int> pos[4]; int act[4]; int nw[4];
        for (int j = 0; j < NL; j++) { for (size_t i = 0; i < s.l[j].size(); i++) if (s.l[j][i]) pos[j].push_back((int)i); act[j] = (int)pos[j].size(); nw[j] = 2 * ((s.n[j] + 15) % 16) + 2; }
        // success: everything has entered the last lap, the earlier laps ended with the guessed seams, all needs 0, a packet
        if (s.n[NL - 1] == A) {
            bool z = true;
            for (int j = 0; j + 1 < NL && z; j++) if ((int)s.l[j].size() != seam[j]) z = false;
            for (unsigned char t : s.l[NL - 1]) if (t && tnu(t)) z = false;
            if (z) {
                bool pk = s.pk != 0; int rn = 0;
                for (unsigned char t : s.l[NL - 1]) { if (!t) { rn++; if (rn >= 3) pk = true; } else rn = 0; }
                if (pk) return true;
            }
        }
        auto push = [&](ST &t) { for (int j = 0; j < NL; j++) if (capl(t.l[j])) t.pk = 1; std::string k = keyof(t); if (seen.insert(k).second) stack.push_back(t); };
        auto enter = [&](ST &t, int j, int nu, int gap, int f) {
            int rank = 2 * (t.n[j] % 16) + 2;
            if (t.lf[j]) rank = (2 * ((t.n[j] + 15) % 16) + 2 + 31) % 32;
            Lst n; n.push_back((unsigned char)(1 + nu + 3 * rank));
            int gg = gap + ((t.n[j] == 0 && j > 0) ? seam[j - 1] : 0);
            for (int q = 0; q < gg; q++) n.push_back(0);
            n.insert(n.end(), t.l[j].begin(), t.l[j].end()); t.l[j].swap(n); t.n[j]++; t.lf[j] = (unsigned char)f;
        };
        // lap 0: ADD from the ring
        if (act[0] < KWIN && s.n[0] < A) { ST t = s; int c = car_of(s.n[0]); enter(t, 0, r.nu[c], r.gam[c], 0); push(t); }
        for (int j = 0; j < NL; j++) {
            // JUMP in lap j
            { std::vector<Lst> out; jumps(s.l[j], nw[j], out); for (Lst &l : out) { ST t = s; t.l[j] = l; push(t); } }
            // RETIRE from lap j (into lap j+1, or out of the last lap with need 0)
            if (act[j] > 0 && !s.lf[j]) {
                int last = pos[j][act[j] - 1]; bool last_oldest = true;
                for (int i : pos[j]) if (i != last && older(nw[j], s.l[j][i], s.l[j][last])) last_oldest = false;
                bool final_lap = (j == NL - 1);
                if (last_oldest && (final_lap ? tnu(s.l[j][last]) == 0 : act[j + 1] < KWIN)) {
                    ST t = s; int room = (int)s.l[j].size() - 1 - last;
                    if (final_lap) { if (room >= 3) t.pk = 1; } else enter(t, j + 1, tnu(s.l[j][last]), room, 0);
                    t.l[j].resize(last); push(t);
                }
                if (act[j] >= 2) {
                    int x = pos[j][act[j] - 2]; bool ok = older(nw[j], s.l[j][x], s.l[j][last]);
                    for (int i : pos[j]) if (i != last && i != x && (older(nw[j], s.l[j][i], s.l[j][x]) || older(nw[j], s.l[j][i], s.l[j][last]))) ok = false;
                    if (ok && (final_lap ? (tnu(s.l[j][x]) == 0 && tnu(s.l[j][last]) == 0) : act[j + 1] + 1 < KWIN + (KWIN == 2 ? 1 : 0))) {
                        ST t = s; int room = (int)s.l[j].size() - 1 - last; int between = last - x - 1;
                        if (final_lap) { if (room >= 3 || between >= 3) t.pk = 1; }
                        else { enter(t, j + 1, tnu(s.l[j][last]), room, 1); enter(t, j + 1, tnu(s.l[j][x]), between, 0); }
                        t.l[j].resize(x); push(t);
                    }
                }
            }
        }
    }
    return false;
}
int main(int argc, char **argv) {
    A = atoi(argv[1]); NL = atoi(argv[2]); size_t maxstates = (size_t)atoll(argv[3]); int verbose = argc > 4 ? atoi(argv[4]) : 0;
    if (argc > 5) KWIN = atoi(argv[5]);
    int maxdefer = argc > 6 ? atoi(argv[6]) : 0;
    if (argc > 7) MAXSEAM = atoi(argv[7]);
    char line[8192]; long ring = 0, okc = 0;
    while (fgets(line, sizeof line, stdin)) {
        std::vector<int> v; char *q = line; while (true) { char *e; long x = strtol(q, &e, 10); if (e == q) break; v.push_back((int)x); q = e; }
        if ((int)v.size() != 2 * A) continue;
        Ring r0; r0.nu.resize(A); r0.gam.resize(A);
        for (int i = 0; i < A; i++) { r0.nu[i] = v[2 * i]; r0.gam[i] = v[2 * i + 1]; }
        ring++;
        int best = 0, bestd = -1;
        std::vector<int> cand; for (int i = 0; i < A; i++) if (r0.nu[i] == 1 && r0.nu[(i + 1) % A] == 1) cand.push_back(i);
        for (int nd = 0; nd <= maxdefer && bestd < 0; nd++) {
            if (nd > (int)cand.size()) break;
            std::vector<int> idx(nd); for (int i = 0; i < nd; i++) idx[i] = i;
            while (true) {
                bool disjoint = true; std::vector<char> used(A, 0);
                for (int i = 0; i < nd && disjoint; i++) { int a1 = cand[idx[i]], a2 = (a1 + 1) % A; if (used[a1] || used[a2]) disjoint = false; used[a1] = used[a2] = 1; }
                if (disjoint) {
                    Ring r = r0; for (int i = 0; i < A; i++) if (used[i]) r.nu[i] = 0;
                    int cnt = 0;
                    for (int o = 0; o < A; o++) {
                        bool okk = false; int seam[4] = {0, 0, 0, 0};
                        int total = 1; for (int j = 0; j + 1 < NL; j++) total *= (MAXSEAM + 1);
                        for (int code = 0; code < total && !okk; code++) { int c = code; for (int j = 0; j + 1 < NL; j++) { seam[j] = c % (MAXSEAM + 1); c /= (MAXSEAM + 1); } okk = run(r, o, maxstates, seam); }
                        if (verbose == 2) { printf("O %d %d :", okk ? 1 : 0, o); for (int i = 0; i < A; i++) printf(" %d;%d", r.nu[i], r.gam[i]); printf("\n"); }
                        if (okk) { cnt++; if (!verbose) break; }
                    }
                    if (cnt > best) best = cnt;
                    if (cnt > 0) { bestd = nd; break; }
                }
                int i = nd - 1; while (i >= 0 && idx[i] == (int)cand.size() - nd + i) i--;
                if (i < 0) break;
                idx[i]++; for (int j = i + 1; j < nd; j++) idx[j] = idx[j - 1] + 1;
            }
        }
        if (bestd < 0) { printf("ring %ld: no schedule with %d laps:", ring, NL); for (int i = 0; i < A; i++) printf(" %d;%d", r0.nu[i], r0.gam[i]); printf("\n"); }
        else { okc++; if (verbose) printf("ring %ld: %d laps from %d of %d origins, %d deferred pairs\n", ring, NL, best, A, bestd); }
        fflush(stdout);
    }
    printf("rings=%ld, %d laps enough (K=%d): %ld\n", ring, NL, KWIN, okc);
    return 0;
}
