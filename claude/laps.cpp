// Laps in the moving frame (large codes), ring level, with owed returns carried from lap to lap.
//
// Ring word: right-movers 0..a-1 going right in their present order, each with
//   nu  in {0,1,2}  number of pairings still required,
//   gam             left-movers between it and the next right-mover,
//   f   in {0,1}    1 if it has jumped over its left neighbour, which is older and still owes the return.
// A lap with origin o handles the right-movers o, o-1, ..., o+1 in this order with a window of at most K of them:
//   list of tokens  L^(a0) X1 L^(a1) X2 ... | boundary     (boundary = last finished right-mover, or o+1 before its turn)
//   ADD    : the next right-mover enters on the left with its gap (only if fewer than K are in the window)
//   JUMP   : a right-mover of the window jumps over the next three tokens of the list
//              perfect  : left-movers or newer right-movers
//              type (a) : exactly one older right-mover, it and the jumper needy; both needs - 1
//   RETIRE : the rightmost right-mover of the window if it is the oldest one;
//            or (if STRICT = 0) the two rightmost X, Y if X is the oldest and Y the second oldest (Y keeps f = 1)
//   runs of six or more left-movers are shortened by three (a triple that is carried along; sound, see notes)
// Success: all needs 0 and three left-movers together somewhere (or a triple was dropped).
//
// For every ring: the least number of laps after which success is possible (breadth-first over ring words, all
// admissible origins), up to maxlaps.
// usage: laps a maxlaps maxfrontier [verbose] [K=3] [strict=0]     stdin: lines "h0 g0 h1 g1 ..."
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <algorithm>
static int A, KWIN = 3, STRICT = 0, TMOVE = 0;   // TMOVE: a left-mover may jump left over three right-movers of the window
struct Ring { std::vector<int> nu, gam, f; };
static std::string canon(const Ring &r) {
    std::string best;
    for (int s = 0; s < A; s++) {
        std::string t; t.reserve(3 * A);
        for (int i = 0; i < A; i++) { int j = (i + s) % A; t.push_back((char)(48 + r.nu[j])); t.push_back((char)(48 + r.gam[j])); t.push_back((char)(48 + r.f[j])); }
        if (best.empty() || t < best) best = t;
    }
    return best;
}
static Ring from_canon(const std::string &t) { Ring r; r.nu.resize(A); r.gam.resize(A); r.f.resize(A); for (int i = 0; i < A; i++) { r.nu[i] = t[3 * i] - 48; r.gam[i] = t[3 * i + 1] - 48; r.f[i] = t[3 * i + 2] - 48; } return r; }
struct LS {
    int nread;
    std::vector<unsigned char> lst;   // 0 = L, else 1 + nu + 3 * rank
    std::vector<unsigned char> out;   // emitted (nu, gap, f) triples in order of retirement
    unsigned char dropped;
};
static std::string keyof(const LS &s) {
    std::string k; k.push_back((char)s.nread); k.push_back((char)s.dropped);
    k.append((const char *)s.lst.data(), s.lst.size()); k.push_back((char)255);
    k.append((const char *)s.out.data(), s.out.size());
    return k;
}
static inline int tnu(unsigned char t) { return (t - 1) % 3; }
static inline int trank(unsigned char t) { return (t - 1) / 3; }
static void cap(LS &s) {
    std::vector<unsigned char> n; int run = 0;
    for (size_t i = 0; i <= s.lst.size(); i++) {
        if (i < s.lst.size() && s.lst[i] == 0) { run++; continue; }
        while (run >= 6) { run -= 3; s.dropped = 1; }
        for (int j = 0; j < run; j++) n.push_back(0);
        run = 0;
        if (i < s.lst.size()) n.push_back(s.lst[i]);
    }
    s.lst.swap(n);
}
static bool lap(const Ring &r, int o, std::unordered_set<std::string> &outcomes, size_t maxstates) {
    std::vector<LS> stack; std::unordered_set<std::string> seen;
    LS s0; s0.nread = 0; s0.dropped = 0;
    stack.push_back(s0); seen.insert(keyof(s0));
    bool success = false;
    auto car_of = [&](int k) { return ((o - k) % A + A) % A; };
    while (!stack.empty()) {
        LS s = stack.back(); stack.pop_back();
        if (seen.size() > maxstates) break;
        {
            bool allzero = true;
            for (int k = s.nread; k < A && allzero; k++) if (r.nu[car_of(k)] != 0) allzero = false;
            for (size_t i = 0; i < s.lst.size() && allzero; i++) if (s.lst[i] && tnu(s.lst[i]) != 0) allzero = false;
            for (size_t i = 0; i + 2 < s.out.size() && allzero; i += 3) if (s.out[i] != 0) allzero = false;
            if (allzero) {
                bool pk = s.dropped != 0;
                int lead = 0; while (lead < (int)s.lst.size() && s.lst[lead] == 0) lead++;
                int run = 0;
                for (size_t i = 0; i < s.lst.size(); i++) { if (s.lst[i] == 0) { run++; if (run >= 3) pk = true; } else run = 0; }
                if (s.nread < A && lead + r.gam[car_of(s.nread)] >= 3) pk = true;
                for (int k = s.nread + 1; k < A; k++) if (r.gam[car_of(k)] >= 3) pk = true;
                for (size_t i = 1; i < s.out.size(); i += 3) if (s.out[i] >= 3) pk = true;
                if (pk) success = true;
            }
        }
        // active right-movers, from left to right
        std::vector<int> pos; for (size_t i = 0; i < s.lst.size(); i++) if (s.lst[i]) pos.push_back((int)i);
        int nact = (int)pos.size();
        if (s.nread == A && nact == 0) {
            Ring q; q.nu.assign(A, 0); q.gam.assign(A, 0); q.f.assign(A, 0);
            // retirement order = spatial order from right to left
            for (int k = 0; k < A; k++) { int c = car_of(k); q.nu[c] = s.out[3 * k]; q.gam[c] = s.out[3 * k + 1]; q.f[c] = s.out[3 * k + 2]; }
            q.gam[car_of(0)] += (int)s.lst.size();
            bool okc = true; for (int i = 0; i < A; i++) if (q.gam[i] > 9) okc = false;
            if (okc) outcomes.insert(canon(q) + (s.dropped ? "D" : ""));
            continue;
        }
        auto push = [&](LS &t) { cap(t); std::string k = keyof(t); if (seen.insert(k).second) stack.push_back(t); };
        // ADD
        if (nact < KWIN && s.nread < A) {
            LS t = s; int c = car_of(s.nread);
            int rank = 2 * s.nread + 2;
            if (s.nread > 0 && r.f[car_of(s.nread - 1)]) rank = 2 * (s.nread - 1) + 1;     // older than its right neighbour
            std::vector<unsigned char> n; n.push_back((unsigned char)(1 + r.nu[c] + 3 * rank));
            for (int j = 0; j < r.gam[c]; j++) n.push_back(0);
            n.insert(n.end(), t.lst.begin(), t.lst.end());
            t.lst.swap(n); t.nread++;
            push(t);
        }
        // RETIRE
        if (nact > 0) {
            int oldest = 1000, second = 1000;
            for (int i : pos) { int rk = trank(s.lst[i]); if (rk < oldest) { second = oldest; oldest = rk; } else if (rk < second) second = rk; }
            int last = pos[nact - 1];
            // a right-mover that is read while its swapped partner is not yet in the window must wait
            bool partner_missing = (s.nread < A && s.nread > 0 && r.f[car_of(s.nread - 1)]);
            if (trank(s.lst[last]) == oldest && !(partner_missing && nact == 1)) {
                LS t = s; int room = (int)s.lst.size() - 1 - last;
                t.out.push_back((unsigned char)tnu(s.lst[last])); t.out.push_back((unsigned char)room); t.out.push_back(0);
                t.lst.resize(last);
                push(t);
            }
            if (!STRICT && nact >= 2) {
                int x = pos[nact - 2];
                if (trank(s.lst[x]) == oldest && trank(s.lst[last]) == second && !(partner_missing && nact == 2)) {
                    LS t = s; int room = (int)s.lst.size() - 1 - last; int between = last - x - 1;
                    t.out.push_back((unsigned char)tnu(s.lst[last])); t.out.push_back((unsigned char)room); t.out.push_back(1);
                    t.out.push_back((unsigned char)tnu(s.lst[x])); t.out.push_back((unsigned char)between); t.out.push_back(0);
                    t.lst.resize(x);
                    push(t);
                }
            }
        }
        // JUMP
        for (size_t p = 0; p + 3 < s.lst.size(); p++) {
            unsigned char x = s.lst[p]; if (!x) continue;
            int larger = 0, which = -1;
            for (int i = 1; i <= 3; i++) { unsigned char u = s.lst[p + i]; if (u && trank(u) < trank(x)) { larger++; which = i; } }
            if (larger >= 2) continue;
            LS t = s;
            unsigned char w1 = s.lst[p + 1], w2 = s.lst[p + 2], w3 = s.lst[p + 3], jx = x;
            if (larger == 1) {
                unsigned char u = s.lst[p + which];
                if (tnu(x) == 0 || tnu(u) == 0) continue;
                unsigned char u2 = (unsigned char)(u - 1); jx = (unsigned char)(x - 1);
                if (which == 1) w1 = u2; else if (which == 2) w2 = u2; else w3 = u2;
            }
            t.lst[p] = w1; t.lst[p + 1] = w2; t.lst[p + 2] = w3; t.lst[p + 3] = jx;
            push(t);
        }
    }
    return success;
}
// One lap only: can all needs be served in a single lap with origin o?  The emitted word is not kept; a
// right-mover may retire only with need 0.  State = (number read, list, packet seen among finished gaps, dropped).
static bool onelap(const Ring &r, int o, size_t maxstates) {
    struct FS { int nread; std::vector<unsigned char> lst; unsigned char pk, dropped; };
    std::vector<FS> stack; std::unordered_set<std::string> seen;
    auto keyf = [&](const FS &s) { std::string k; k.push_back((char)(s.nread & 127)); k.push_back((char)(s.nread >> 7)); k.push_back((char)(s.pk | (s.dropped << 1))); k.append((const char *)s.lst.data(), s.lst.size()); return k; };
    auto capf = [&](FS &s) {
        std::vector<unsigned char> n; int run = 0;
        for (size_t i = 0; i <= s.lst.size(); i++) {
            if (i < s.lst.size() && s.lst[i] == 0) { run++; continue; }
            while (run >= 6) { run -= 3; s.dropped = 1; }
            for (int j = 0; j < run; j++) n.push_back(0);
            run = 0;
            if (i < s.lst.size()) n.push_back(s.lst[i]);
        }
        s.lst.swap(n);
    };
    auto car_of = [&](int k) { return ((o - k) % A + A) % A; };
    std::vector<char> zero_from(A + 1, 1), big_after(A + 1, 0);
    for (int k = A - 1; k >= 0; k--) { zero_from[k] = zero_from[k + 1] && r.nu[car_of(k)] == 0; big_after[k] = big_after[k + 1] || (k + 1 < A && r.gam[car_of(k + 1)] >= 3); }
    FS s0; s0.nread = 0; s0.pk = 0; s0.dropped = 0; stack.push_back(s0); seen.insert(keyf(s0));
    while (!stack.empty()) {
        FS s = stack.back(); stack.pop_back();
        if (seen.size() > maxstates) return false;
        bool actzero = true; for (size_t i = 0; i < s.lst.size(); i++) if (s.lst[i] && tnu(s.lst[i]) != 0) { actzero = false; break; }
        if (actzero && zero_from[s.nread]) {
            bool pk = s.pk || s.dropped;
            int lead = 0; while (lead < (int)s.lst.size() && s.lst[lead] == 0) lead++;
            int run = 0; for (size_t i = 0; i < s.lst.size(); i++) { if (s.lst[i] == 0) { run++; if (run >= 3) pk = true; } else run = 0; }
            if (s.nread < A && lead + r.gam[car_of(s.nread)] >= 3) pk = true;
            if (s.nread < A && big_after[s.nread]) pk = true;
            if (pk) return true;
        }
        std::vector<int> pos; for (size_t i = 0; i < s.lst.size(); i++) if (s.lst[i]) pos.push_back((int)i);
        int nact = (int)pos.size();
        auto push = [&](FS &t) { capf(t); std::string k = keyf(t); if (seen.insert(k).second) stack.push_back(t); };
        int nw = 2 * ((s.nread + 15) % 16) + 2;      // rank of the newest right-mover that has entered
        auto older = [&](unsigned char x, unsigned char y) { int dx = ((nw - trank(x)) % 32 + 32) % 32, dy = ((nw - trank(y)) % 32 + 32) % 32; return dx > dy; };
        if (nact < KWIN && s.nread < A) {
            FS t = s; int c = car_of(s.nread);
            int rank = 2 * (s.nread % 16) + 2;
            std::vector<unsigned char> n; n.push_back((unsigned char)(1 + r.nu[c] + 3 * rank));
            for (int j = 0; j < r.gam[c]; j++) n.push_back(0);
            n.insert(n.end(), t.lst.begin(), t.lst.end());
            t.lst.swap(n); t.nread++;
            push(t);
        }
        if (nact > 0) {
            int last = pos[nact - 1]; bool last_oldest = true;
            for (int i : pos) if (i != last && older(s.lst[i], s.lst[last])) last_oldest = false;
            if (last_oldest && tnu(s.lst[last]) == 0) {
                FS t = s; int room = (int)s.lst.size() - 1 - last; if (room >= 3) t.pk = 1;
                t.lst.resize(last); push(t);
            }
            if (!STRICT && nact >= 2) {
                int x = pos[nact - 2]; bool ok = older(s.lst[x], s.lst[last]);
                for (int i : pos) if (i != last && i != x && (older(s.lst[i], s.lst[x]) || older(s.lst[i], s.lst[last]))) ok = false;
                if (ok && tnu(s.lst[x]) == 0 && tnu(s.lst[last]) == 0) {
                    FS t = s; int room = (int)s.lst.size() - 1 - last; int between = last - x - 1; if (room >= 3 || between >= 3) t.pk = 1;
                    t.lst.resize(x); push(t);
                }
            }
            if (TMOVE) for (size_t p0 = 0; p0 + 3 < s.lst.size(); p0++) {
                // three right-movers followed by a left-mover: the left-mover jumps left over them (perfect);
                // every need goes up by one modulo 3 (the code drops by one).  Allowed when at least one need is 2
                // (TMOVE = 1) or always (TMOVE = 2).
                unsigned char x1 = s.lst[p0], x2 = s.lst[p0 + 1], x3 = s.lst[p0 + 2];
                if (!x1 || !x2 || !x3 || s.lst[p0 + 3]) continue;
                int n1 = tnu(x1), n2 = tnu(x2), n3 = tnu(x3);
                if (TMOVE == 1 && n1 != 2 && n2 != 2 && n3 != 2) continue;
                FS t = s;
                t.lst[p0] = 0;
                t.lst[p0 + 1] = (unsigned char)(x1 - n1 + (n1 + 1) % 3);
                t.lst[p0 + 2] = (unsigned char)(x2 - n2 + (n2 + 1) % 3);
                t.lst[p0 + 3] = (unsigned char)(x3 - n3 + (n3 + 1) % 3);
                push(t);
            }
            for (size_t p0 = 0; p0 + 3 < s.lst.size(); p0++) {
                unsigned char x = s.lst[p0]; if (!x) continue;
                int larger = 0, which = -1;
                for (int i = 1; i <= 3; i++) { unsigned char u = s.lst[p0 + i]; if (u && older(u, x)) { larger++; which = i; } }
                if (larger >= 2) continue;
                FS t = s;
                unsigned char w1 = s.lst[p0 + 1], w2 = s.lst[p0 + 2], w3 = s.lst[p0 + 3], jx = x;
                if (larger == 1) {
                    unsigned char u = s.lst[p0 + which];
                    if (tnu(x) == 0 || tnu(u) == 0) continue;
                    unsigned char u2 = (unsigned char)(u - 1); jx = (unsigned char)(x - 1);
                    if (which == 1) w1 = u2; else if (which == 2) w2 = u2; else w3 = u2;
                }
                t.lst[p0] = w1; t.lst[p0 + 1] = w2; t.lst[p0 + 2] = w3; t.lst[p0 + 3] = jx;
                push(t);
            }
        }
    }
    return false;
}
// least number of laps for the ring r0 (needs as given), or -1
static int solve_ring(const Ring &r0, int maxlaps, size_t maxfront, size_t *fszout) {
    std::unordered_set<std::string> front; front.insert(canon(r0)); std::unordered_set<std::string> allseen = front;
    int found = -1; size_t fsz = 1;
    // a ring that already has all needs 0 and a packet
    { bool z = true, pk = false; for (int i = 0; i < A; i++) { if (r0.nu[i]) z = false; if (r0.gam[i] >= 3) pk = true; } if (z && pk) return 0; }
    for (int lp = 1; lp <= maxlaps && found < 0; lp++) {
        std::unordered_set<std::string> next;
        for (const std::string &cw : front) {
            std::string base = cw; if (!base.empty() && base.back() == 'D') base.pop_back();
            Ring r = from_canon(base);
            for (int o = 0; o < A && found < 0; o++) {
                if (r.f[(o + 1) % A]) continue;
                std::unordered_set<std::string> oc;
                if (lap(r, o, oc, 400000)) { found = lp; break; }
                for (const std::string &w : oc) if (allseen.insert(w).second) next.insert(w);
            }
            if (found >= 0) break;
            if (next.size() > maxfront) break;
        }
        front.swap(next); fsz = front.size();
        if (front.empty()) break;
    }
    if (fszout) *fszout = fsz;
    return found;
}
int main(int argc, char **argv) {
    A = atoi(argv[1]); int maxlaps = atoi(argv[2]); size_t maxfront = (size_t)atoll(argv[3]); int verbose = argc > 4 ? atoi(argv[4]) : 0;
    if (argc > 5) KWIN = atoi(argv[5]);
    if (argc > 6) STRICT = atoi(argv[6]);
    if (argc > 8) TMOVE = atoi(argv[8]);
    int maxdefer = argc > 7 ? atoi(argv[7]) : 0;      // number of adjacent pairs with needs (1,1) that may be left for the end (Lemma 18)
    char line[4096]; long ring = 0; std::vector<long> hist(maxlaps + 3, 0); std::vector<long> dhist(maxdefer + 1, 0);
    while (fgets(line, sizeof line, stdin)) {
        std::vector<int> v; char *q = line; while (true) { char *e; long x = strtol(q, &e, 10); if (e == q) break; v.push_back((int)x); q = e; }
        if ((int)v.size() != 2 * A) continue;
        Ring r0; r0.nu.resize(A); r0.gam.resize(A); r0.f.assign(A, 0);
        for (int i = 0; i < A; i++) { r0.nu[i] = v[2 * i]; r0.gam[i] = v[2 * i + 1]; }
        ring++;
        int found = -1, usedd = 0; size_t fsz = 0;
        if (maxlaps == 0) {
            // fast mode: number of origins from which one lap is enough (with up to maxdefer deferred pairs)
            int best = 0, bestd = -1;
            std::vector<int> cand0; for (int i = 0; i < A; i++) if (r0.nu[i] == 1 && r0.nu[(i + 1) % A] == 1) cand0.push_back(i);
            for (int nd = 0; nd <= maxdefer && bestd < 0; nd++) {
                std::vector<int> idx(nd); for (int i = 0; i < nd; i++) idx[i] = i;
                if (nd > (int)cand0.size()) break;
                while (true) {
                    bool disjoint = true; std::vector<char> used(A, 0);
                    for (int i = 0; i < nd && disjoint; i++) { int a1 = cand0[idx[i]], a2 = (a1 + 1) % A; if (used[a1] || used[a2]) disjoint = false; used[a1] = used[a2] = 1; }
                    if (disjoint) {
                        Ring r = r0; for (int i = 0; i < A; i++) if (used[i]) r.nu[i] = 0;
                        int cnt = 0; for (int o = 0; o < A; o++) if (onelap(r, o, maxfront)) cnt++;
                        if (cnt > best) best = cnt;
                        if (cnt > 0) { bestd = nd; break; }
                    }
                    int i = nd - 1; while (i >= 0 && idx[i] == (int)cand0.size() - nd + i) i--;
                    if (i < 0) break;
                    idx[i]++; for (int j = i + 1; j < nd; j++) idx[j] = idx[j - 1] + 1;
                }
            }
            if (bestd < 0) { hist[1]++; printf("ring %ld: no single lap:", ring); for (int i = 0; i < A; i++) printf(" %d;%d", r0.nu[i], r0.gam[i]); printf("\n"); }
            else { hist[0]++; dhist[bestd]++; if (verbose) printf("ring %ld: one lap from %d of %d origins, %d deferred pairs\n", ring, best, A, bestd); }
            fflush(stdout);
            continue;
        }
        // candidate pairs: right-movers i, i+1 with needs 1, 1
        std::vector<int> cand; for (int i = 0; i < A; i++) if (r0.nu[i] == 1 && r0.nu[(i + 1) % A] == 1) cand.push_back(i);
        for (int nd = 0; nd <= maxdefer && found < 0; nd++) {
            // all sets of nd disjoint candidate pairs
            std::vector<int> idx(nd); for (int i = 0; i < nd; i++) idx[i] = i;
            if (nd > (int)cand.size()) break;
            while (true) {
                bool disjoint = true; std::vector<char> used(A, 0);
                for (int i = 0; i < nd && disjoint; i++) { int a1 = cand[idx[i]], a2 = (a1 + 1) % A; if (used[a1] || used[a2]) disjoint = false; used[a1] = used[a2] = 1; }
                if (disjoint) {
                    Ring r = r0; for (int i = 0; i < A; i++) if (used[i]) r.nu[i] = 0;
                    int res = solve_ring(r, maxlaps, maxfront, &fsz);
                    if (res >= 0) { found = res; usedd = nd; break; }
                }
                int i = nd - 1; while (i >= 0 && idx[i] == (int)cand.size() - nd + i) i--;
                if (i < 0) break;
                idx[i]++; for (int j = i + 1; j < nd; j++) idx[j] = idx[j - 1] + 1;
            }
        }
        if (found < 0) { hist[maxlaps + 1]++; printf("ring %ld: no schedule within %d laps (frontier %zu):", ring, maxlaps, fsz); for (int i = 0; i < A; i++) printf(" %d;%d", r0.nu[i], r0.gam[i]); printf("\n"); }
        else { hist[found]++; dhist[usedd]++; if (verbose) printf("ring %ld: %d laps, %d deferred pairs\n", ring, found, usedd); }
        fflush(stdout);
    }
    printf("rings=%ld\n", ring);
    for (int l = 0; l <= maxlaps; l++) printf("  %d laps: %ld\n", l, hist[l]);
    printf("  none: %ld\n", hist[maxlaps + 1]);
    for (int d = 0; d <= maxdefer; d++) printf("  solved with %d deferred pairs: %ld\n", d, dhist[d]);
    return 0;
}
