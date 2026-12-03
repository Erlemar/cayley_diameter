// Two laps in the moving frame as one pipeline search (large codes), for long rings.
//
// Model as in laps.cpp (window of K right-movers, owed returns may be carried over).  Lap 2 follows lap 1: a
// right-mover that leaves the window of lap 1 enters the window of lap 2 at once, with the gap it got in lap 1.
// A right-mover leaves lap 2 only with need 0.  The last right-mover of the ring (the wall of both laps) must not
// move in lap 1, so that the gap in front of the first right-mover is known when lap 2 starts.
// Success: every need is 0 and three left-movers stand together somewhere (or a triple was dropped).
//
// usage: laps2 a maxstates [verbose] [K=3] [maxdefer=0]     stdin: lines "h0 g0 h1 g1 ..."
// For every ring: the number of origins from which two laps are enough.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <algorithm>
static int A, KWIN = 3;
struct Ring { std::vector<int> nu, gam; };
typedef std::vector<unsigned char> Lst;       // 0 = L, else 1 + nu + 3 * rank (rank 0..31, compared cyclically)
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
// older(x, y) relative to the newest rank nw (ranks live modulo 32)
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
struct ST { int n1, n2; Lst l1, l2; unsigned char pk, last_f; };   // n1 read by lap 1, n2 entered lap 2; last_f: the right-mover that entered lap 2 last has f = 1
static std::string keyof(const ST &s) {
    std::string k; k.push_back((char)(s.n1 & 127)); k.push_back((char)(s.n1 >> 7)); k.push_back((char)(s.n2 & 127)); k.push_back((char)(s.n2 >> 7)); k.push_back((char)(s.pk | (s.last_f << 1)));
    k.append((const char *)s.l1.data(), s.l1.size()); k.push_back((char)255); k.append((const char *)s.l2.data(), s.l2.size());
    return k;
}
static bool twolap(const Ring &r, int o, size_t maxstates, int seam) {
    auto car_of = [&](int k) { return ((o - k) % A + A) % A; };
    std::vector<ST> stack; std::unordered_set<std::string> seen;
    ST s0; s0.n1 = 0; s0.n2 = 0; s0.pk = 0; s0.last_f = 0; stack.push_back(s0); seen.insert(keyof(s0));
    while (!stack.empty()) {
        ST s = stack.back(); stack.pop_back();
        if (seen.size() > maxstates) return false;
        std::vector<int> p1, p2;
        for (size_t i = 0; i < s.l1.size(); i++) if (s.l1[i]) p1.push_back((int)i);
        for (size_t i = 0; i < s.l2.size(); i++) if (s.l2[i]) p2.push_back((int)i);
        int a1 = (int)p1.size(), a2 = (int)p2.size();
        int nw1 = 2 * ((s.n1 + 15) % 16) + 2, nw2 = 2 * ((s.n2 + 15) % 16) + 2;
        // success: everything read, all needs 0, a packet
        if (s.n1 == A && a1 == 0 && (int)s.l1.size() == seam) {
            bool z = true;
            for (unsigned char t : s.l1) if (t && tnu(t)) z = false;
            for (unsigned char t : s.l2) if (t && tnu(t)) z = false;
            if (z) {
                bool pk = s.pk != 0; int run = 0;
                run = 0;
                for (unsigned char t : s.l2) { if (!t) { run++; if (run >= 3) pk = true; } else run = 0; }
                if (pk) return true;
            }
        }
        auto push = [&](ST &t) { if (capl(t.l1)) t.pk = 1; if (capl(t.l2)) t.pk = 1; std::string k = keyof(t); if (seen.insert(k).second) stack.push_back(t); };
        // lap 1: ADD
        if (a1 < KWIN && s.n1 < A) {
            ST t = s; int c = car_of(s.n1); int rank = 2 * (s.n1 % 16) + 2;
            Lst n; n.push_back((unsigned char)(1 + r.nu[c] + 3 * rank));
            for (int j = 0; j < r.gam[c]; j++) n.push_back(0);
            n.insert(n.end(), t.l1.begin(), t.l1.end()); t.l1.swap(n); t.n1++;
            push(t);
        }
        // lap 1: JUMP (the last right-mover of the ring must not move in lap 1)
        {
            std::vector<Lst> out; jumps(s.l1, nw1, out);
            for (Lst &l : out) {
                ST t = s; t.l1 = l; push(t);
            }
        }
        // lap 1: RETIRE into lap 2 (needs room in the window of lap 2)
        if (a1 > 0) {
            int last = p1[a1 - 1]; bool last_oldest = true;
            for (int i : p1) if (i != last && older(nw1, s.l1[i], s.l1[last])) last_oldest = false;
            auto enter2 = [&](ST &t, int nu, int gap, int f) {
                // the right-mover enters lap 2 on the left with gap `gap`; rank by order, older than its right
                // neighbour if that one carries f = 1
                int rank = 2 * (t.n2 % 16) + 2;
                if (t.last_f) rank = (2 * ((t.n2 + 15) % 16) + 2 + 31) % 32;      // one below the previous rank
                Lst n; n.push_back((unsigned char)(1 + nu + 3 * rank));
                int gg = gap + (t.n2 == 0 ? seam : 0);
                for (int j = 0; j < gg; j++) n.push_back(0);
                n.insert(n.end(), t.l2.begin(), t.l2.end()); t.l2.swap(n); t.n2++; t.last_f = (unsigned char)f;
            };
            if (last_oldest && a2 < KWIN) {
                ST t = s; int room = (int)s.l1.size() - 1 - last;
                enter2(t, tnu(s.l1[last]), room, 0);
                t.l1.resize(last); push(t);
            }
            if (a1 >= 2 && a2 + 1 < KWIN) {
                int x = p1[a1 - 2]; bool ok = older(nw1, s.l1[x], s.l1[last]);
                for (int i : p1) if (i != last && i != x && (older(nw1, s.l1[i], s.l1[x]) || older(nw1, s.l1[i], s.l1[last]))) ok = false;
                if (ok) {
                    ST t = s; int room = (int)s.l1.size() - 1 - last; int between = last - x - 1;
                    enter2(t, tnu(s.l1[last]), room, 1);
                    enter2(t, tnu(s.l1[x]), between, 0);
                    t.l1.resize(x); push(t);
                }
            }
        }
        // lap 2: JUMP
        {
            std::vector<Lst> out; jumps(s.l2, nw2, out);
            for (Lst &l : out) { ST t = s; t.l2 = l; push(t); }
        }
        // lap 2: RETIRE with need 0 (single, or a swapped pair) -- not while a swapped partner is still to come
        if (a2 > 0 && !s.last_f) {
            int last = p2[a2 - 1]; bool last_oldest = true;
            for (int i : p2) if (i != last && older(nw2, s.l2[i], s.l2[last])) last_oldest = false;
            if (last_oldest && tnu(s.l2[last]) == 0) {
                ST t = s; int room = (int)s.l2.size() - 1 - last; if (room >= 3) t.pk = 1;
                t.l2.resize(last); push(t);
            }
            if (a2 >= 2) {
                int x = p2[a2 - 2]; bool ok = older(nw2, s.l2[x], s.l2[last]);
                for (int i : p2) if (i != last && i != x && (older(nw2, s.l2[i], s.l2[x]) || older(nw2, s.l2[i], s.l2[last]))) ok = false;
                if (ok && tnu(s.l2[x]) == 0 && tnu(s.l2[last]) == 0) {
                    ST t = s; int room = (int)s.l2.size() - 1 - last; int between = last - x - 1; if (room >= 3 || between >= 3) t.pk = 1;
                    t.l2.resize(x); push(t);
                }
            }
        }
    }
    return false;
}
int main(int argc, char **argv) {
    A = atoi(argv[1]); size_t maxstates = (size_t)atoll(argv[2]); int verbose = argc > 3 ? atoi(argv[3]) : 0;
    if (argc > 4) KWIN = atoi(argv[4]);
    int maxdefer = argc > 5 ? atoi(argv[5]) : 0;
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
                    int cnt = 0; for (int o = 0; o < A; o++) { bool okk = false; for (int sm = 0; sm <= 5 && !okk; sm++) okk = twolap(r, o, maxstates, sm); if (okk) cnt++; }
                    if (cnt > best) best = cnt;
                    if (cnt > 0) { bestd = nd; break; }
                }
                int i = nd - 1; while (i >= 0 && idx[i] == (int)cand.size() - nd + i) i--;
                if (i < 0) break;
                idx[i]++; for (int j = i + 1; j < nd; j++) idx[j] = idx[j - 1] + 1;
            }
        }
        if (bestd < 0) { printf("ring %ld: no two-lap schedule:", ring); for (int i = 0; i < A; i++) printf(" %d;%d", r0.nu[i], r0.gam[i]); printf("\n"); }
        else { okc++; if (verbose) printf("ring %ld: two laps from %d of %d origins, %d deferred pairs\n", ring, best, A, bestd); }
        fflush(stdout);
    }
    printf("rings=%ld, two laps enough: %ld\n", ring, okc);
    return 0;
}
