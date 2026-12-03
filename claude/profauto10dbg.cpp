// profauto8: profauto7.cpp with parallel batches (OpenMP); the caches are protected by locks.  PROF_BATCH = functions
// in one batch (default 256).
// profauto7: clean states of the thin line with exact gadgets (profauto6.cpp), with DEFERRED regions.
//
// Standard part (as before).  A word of letters (h; g) is read leftwards.  The zone of a state is the newest r rows;
// every row on its right is complete.  A state gives the progress of every zone row.  Gadgets are sequences of at
// most GMAX monotone moves between clean arrangements of the zone.  Credit: CR for a letter, 3 for a move, cap CMAX.
//
// New: a sweep that runs to the right.  The player may DEFER everything that is not complete: it will be finished
// later by a front that arrives from the left.  A front state sigma = (x, y, a, b) says: the next two rows to be read
// have the letters y (read first) and x, they have made a and b steps (x: a, y: b), every row on their left is
// complete, and every row on their right is as it was when it was deferred.  V(sigma) is the largest credit that the
// player has once everything from x rightwards is complete (the moves of the front are paid in advance).
//   * deferring from a standard state P: V(sigma) >= credit(P) - 3 (moves that complete the zone "x, y, rows of P"
//     from the progress (a, b, P));
//   * reading a letter l: the row l joins the deferred rows, and V'(x', y', a', b') >= V(y', l, a, b) - 3 (moves from
//     "x' at a', y' at b', l fresh" to "x' complete, y' at a, l at b", in which nothing on the right of l is touched);
//   * launching: when the letters y and then x have been read, the player may fix sigma.  The rows x and y then
//     become ordinary zone rows that only have to make a and b steps (TRUNCATED rows), and the credit is V(sigma).
//     The moves of the front are made after all rows on the left of x are complete; they touch only x, y and tokens
//     on their right, so this is a real sequence of moves.
// The truncated row x must leave room for the row read next: that row v needs c_v - g_v <= a, otherwise the state
// is dropped.  For this test a truncated row stays in the zone as long as it is the newest row.
//
// usage: profauto7 TW GMAX CR CMAX C0 [maxF=2000000] [verbose=1]
// environment: PROF_ALPHA (bit mask of letters), PROF_ROWS (rows of a zone, at most 10), PROF_CONN, PROF_MINDEP,
// PROF_DEFER (largest number of zone rows of a state from which the player may defer, default 3; -1 = never),
// PROF_OUT (file for the word that cannot be read), PROF_WORD (play one word: least moves after each letter)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <queue>
#include <omp.h>
typedef unsigned long long u64;
typedef unsigned __int128 u128;
struct H128 { size_t operator()(u128 k) const { u64 x = (u64)k * 0x9E3779B97F4A7C15ULL ^ ((u64)(k >> 64) + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; return (size_t)x; } };
static int TT = 4, TW = 16, RMAX = 10, GMAX = 10, CR = 4, MC = 3, CMAX = 30, C0 = 4, ALPHA = 63, CONN = 0, MINDEP = 3, DEFER = 3, TAGS = 0, BAND = -1, TOPN = -1, DIRT = 0;
static int CROSS = 0, FRONTSAFE = 0, OVMAX = 1, BLOCKS = 0;
static const int NL = 9;      // letters: digit 3 (h - 1) + g for h = 1, 2; digits 6, 7, 8 are (0;0), (0;1), (0;2)
static inline int LH(int d) { return d < 6 ? d / 3 + 1 : 0; }
static inline int LG(int d) { return d % 3; }
static inline int LC(int d) { return TT - LH(d); }
struct A2 { u64 a, b; bool operator==(const A2 &o) const { return a == o.a && b == o.b; } };
struct A2H { size_t operator()(const A2 &k) const { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; return (size_t)x; } };
static inline A2 packarr(const int *a, int m) { A2 k; k.a = 0; k.b = 0; for (int i = 0; i < m; i++) { if (i < 12) k.a |= (u64)a[i] << (5 * i); else k.b |= (u64)a[i] << (5 * (i - 12)); } k.b |= (u64)m << 59; return k; }
// a zone: rows with codes c (number of left-movers to pass) and g (own left-movers); G = left-movers before the row
struct Zone { int r; int c[12], g[12], G[12]; int NL; int ord[12], inv[12]; };
static inline int zkey(const Zone &z, int k) { return 64 * (z.G[k] + z.c[k]) + 1 + k; }
static void set_zone(Zone &z) { int cum = 0; for (int k = 0; k < z.r; k++) { z.G[k] = cum; cum += z.g[k]; } z.NL = z.r ? z.G[z.r - 1] + std::max(z.c[z.r - 1], 0) : 0;
    for (int k = 0; k < z.r; k++) z.ord[k] = z.inv[k] = k;
    if (CROSS) { for (int k = 0; k < z.r; k++) z.NL = std::max(z.NL, z.G[k] + std::max(z.c[k], 0));
        for (int i = 1; i < z.r; i++) { int v = z.ord[i], j = i; while (j > 0 && zkey(z, z.ord[j - 1]) > zkey(z, v)) { z.ord[j] = z.ord[j - 1]; j--; } z.ord[j] = v; }
        for (int t = 0; t < z.r; t++) z.inv[z.ord[t]] = t; } }
static int build(const Zone &z, const int *p, int *a, int *tyr, int *rowofrank) {
    int r = z.r; int m = 0; int keyf[48], ty[48], row[48];
    for (int j = 0; j <= z.NL; j++) {
        if (j > 0) { keyf[m] = 64 * j; ty[m] = 1; row[m] = -1; m++; }
        for (int t = 0; t < r; t++) { int k = z.ord[t]; if (z.G[k] + p[k] == j) { keyf[m] = 64 * (z.G[k] + z.c[k]) + 1 + k; ty[m] = 0; row[m] = k; m++; } }
    }
    for (int i = 0; i < m; i++) { int rk = 0; for (int j = 0; j < m; j++) if (keyf[j] < keyf[i]) rk++; a[i] = rk; tyr[rk] = ty[i]; rowofrank[rk] = row[i]; }
    return m;
}
static inline bool is_clean(const int *a, int m, const int *tyr) { int lr = -1, ll = -1; for (int i = 0; i < m; i++) { if (tyr[a[i]] == 0) { if (a[i] < lr || a[i] < ll) return false; lr = a[i]; } else { if (a[i] < ll) return false; ll = a[i]; } } return true; }
struct Edge { std::string to; int cost; };      // to = progress of every zone row (one byte each)
static std::unordered_map<std::string, std::vector<Edge> > GCACHE; static long long gnodes = 0, gcalls = 0; static omp_lock_t GLOCK, PLOCK;
// macro edges: exact cost of local rearrangements of at most six neighbouring tokens, with spectators (mactab.cpp)
static std::unordered_map<std::string, std::vector<std::pair<std::string, int> > > MACRO; static int MACMAX = 6, MACW = 6, MACMIN = 1;      // largest cost, largest window and least cost of the macro edges that are used
// gadgets of a zone from the clean progress p; a zone that is not consistent has none
static const std::vector<Edge> &gadgets(const Zone &z, const int *p, bool safe = false) {
    std::string key; key.reserve(3 * z.r + 1); for (int k = 0; k < z.r; k++) { key += (char)(48 + z.c[k]); key += (char)(48 + z.g[k]); key += (char)(48 + p[k]); } if (safe) key += (char)33;
    { const std::vector<Edge> *hit = 0; omp_set_lock(&GLOCK); auto it = GCACHE.find(key); if (it != GCACHE.end()) hit = &it->second; omp_unset_lock(&GLOCK); if (hit) return *hit; }
    std::vector<Edge> out; long long mynodes = 0;
    auto finish = [&]() -> const std::vector<Edge> & { omp_set_lock(&GLOCK); auto it2 = GCACHE.find(key); const std::vector<Edge> *res; if (it2 == GCACHE.end()) { std::vector<Edge> &v = GCACHE[key]; v.swap(out); res = &v; gcalls++; gnodes += mynodes; } else res = &it2->second; omp_unset_lock(&GLOCK); return *res; };
    int r = z.r;
    // consistency: the right-movers stand and end in the order of the rows
    for (int k = 0; k + 1 < r; k++) { if (z.G[k] + p[k] > z.G[k + 1] + p[k + 1]) return finish(); if (z.G[k] + z.c[k] > z.G[k + 1] + z.c[k + 1]) return finish(); }
    for (int k = 0; k < r; k++) if (p[k] > z.c[k] || z.G[k] + z.c[k] > z.NL) return finish();
    int a0[48], tyr[48], rowofrank[48]; int m = build(z, p, a0, tyr, rowofrank); if (m > 24) return finish();
    std::unordered_map<A2, int, A2H> seen; seen[packarr(a0, m)] = 0;
    std::vector<std::vector<int> > layer, next; { std::vector<int> st(a0, a0 + m); st.push_back(100); st.push_back(-100); layer.push_back(st); }
    std::map<std::string, int> found;
    for (int d = 1; d <= GMAX && !layer.empty(); d++) { next.clear();
        for (size_t t = 0; t < layer.size(); t++) { int a[48]; memcpy(a, layer[t].data(), sizeof(int) * m); int slo = layer[t][m], shi = layer[t][m + 1];
            int pos0 = 0; if (safe) { for (int i = 0; i < m; i++) if (tyr[a[i]] == 0 && rowofrank[a[i]] == 0) { pos0 = i; break; } }
            for (int q = pos0; q + 3 < m; q++) for (int dir = 0; dir < 2; dir++) {
                if (CONN >= 0 && shi >= slo && (q > shi + CONN || q + 3 < slo - CONN)) continue;
                int dl = 0;
                if (dir == 0) { for (int i = 1; i <= 3; i++) dl += (a[q + i] < a[q]) ? -1 : 1; } else { for (int i = 0; i <= 2; i++) dl += (a[q + i] > a[q + 3]) ? -1 : 1; }
                if (dl != -3 && dl != -1) continue;
                int b[48]; memcpy(b, a, sizeof(int) * m);
                if (dir == 0) { int x = b[q]; b[q] = b[q + 1]; b[q + 1] = b[q + 2]; b[q + 2] = b[q + 3]; b[q + 3] = x; } else { int x = b[q + 3]; b[q + 3] = b[q + 2]; b[q + 2] = b[q + 1]; b[q + 1] = b[q]; b[q] = x; }
                A2 kk = packarr(b, m); if (seen.count(kk)) continue; seen[kk] = d; mynodes++;
                if (is_clean(b, m, tyr)) { std::string pp(r, '0'); int cl = 0; for (int i = 0; i < m; i++) { if (tyr[b[i]] == 1) cl++; else { int k = rowofrank[b[i]]; pp[k] = (char)(48 + cl - z.G[k]); } }
                    if (!found.count(pp)) found[pp] = d; }
                else if (d < GMAX) { std::vector<int> st(b, b + m); st.push_back(std::min(slo, q)); st.push_back(std::max(shi, q + 3)); next.push_back(st); }
            } }
        layer.swap(next); }
    if (!MACRO.empty()) { char ts[48]; for (int i = 0; i < m; i++) ts[i] = tyr[a0[i]] == 0 ? 49 : 48;
        int pos00 = 0; if (safe) { for (int i = 0; i < m; i++) if (tyr[a0[i]] == 0 && rowofrank[a0[i]] == 0) { pos00 = i; break; } }
        for (int w = 2; w <= MACW && w <= m; w++) for (int o = pos00; o + w <= m; o++) { std::string bs(ts + o, w); auto itm = MACRO.find(bs); if (itm == MACRO.end()) continue;
            for (auto &mc : itm->second) { if (mc.second > MACMAX || mc.second < MACMIN) continue; int b[48]; memcpy(b, a0, sizeof(int) * m); int rt[8], lt[8], nr = 0, nl = 0; for (int j = 0; j < w; j++) { if (ts[o + j] == 49) rt[nr++] = a0[o + j]; else lt[nl++] = a0[o + j]; }
                int ir = 0, il = 0; for (int j = 0; j < w; j++) b[o + j] = mc.first[j] == 49 ? rt[ir++] : lt[il++];
                if (!is_clean(b, m, tyr)) continue;
                std::string pp(r, 48); int cl = 0; for (int i = 0; i < m; i++) { if (tyr[b[i]] == 1) cl++; else { int k = rowofrank[b[i]]; pp[k] = (char)(48 + cl - z.G[k]); } }
                auto itf = found.find(pp); if (itf == found.end() || itf->second > mc.second) found[pp] = mc.second; } } }
    for (auto &e : found) out.push_back(Edge{ e.first, e.second });
    return finish();
}
// states of the standard part: key = r, then for each row progress (3 bits) and truncation (3 bits: 0 none, else code + 1)
// (the high half of the 128-bit key is the code of the open pairs, see below)
static inline u128 skey(int r, const int *p, const int *tr) { u64 k = (u64)r; for (int i = 0; i < r; i++) k |= ((u64)p[i] | ((u64)(tr[i] + 1) << 3)) << (4 + 6 * i); return k; }
static inline int sunkey(u128 kk, int *p, int *tr) { u64 k = (u64)kk; int r = (int)(k & 15); for (int i = 0; i < r; i++) { int v = (int)((k >> (4 + 6 * i)) & 63); p[i] = v & 7; tr[i] = (v >> 3) - 1; } return r; }
typedef std::unordered_map<u128, int, H128> Func;
static void zone_of(const int *ctx, int r, const int *tr, Zone &z) { z.r = r; for (int k = 0; k < r; k++) { z.g[k] = LG(ctx[k]); z.c[k] = (tr[k] >= 0 && tr[k] < 5) ? tr[k] : LC(ctx[k]); } set_zone(z); }
// ---- states with open pairs (dirt) ----
static inline u64 dirtof(u128 k) { return (u64)(k >> 64); }
static inline u128 withdirt(u128 k, u64 d) { return (u128)(u64)k | ((u128)d << 64); }
static int BONDONLY = 0, DEVMASK = 0;
static inline int dent(int type, int x, int shape) { return (type << 7) | (x << 2) | shape; }
static inline u64 dpack(int e1, int e2) { if (e1 == 0) { e1 = e2; e2 = 0; } if (e2 != 0 && e2 < e1) { int t = e1; e1 = e2; e2 = t; } return (u64)e1 | ((u64)e2 << 8); }
// applies a deviation entry to the ranks at the positions pos[x], pos[x+1], (pos[x+2])
static bool dapply(int *a, const int *pos, int n, int e) { int x = (e >> 2) & 31, sh = e & 3; if (sh == 0) return true;
    if (sh == 1) { if (x + 1 >= n) return false; int t = a[pos[x]]; a[pos[x]] = a[pos[x + 1]]; a[pos[x + 1]] = t; return true; }
    if (x + 2 >= n) return false; int r0 = a[pos[x]], r1 = a[pos[x + 1]], r2 = a[pos[x + 2]];
    if (sh == 2) { a[pos[x]] = r1; a[pos[x + 1]] = r2; a[pos[x + 2]] = r0; } else { a[pos[x]] = r2; a[pos[x + 1]] = r0; a[pos[x + 2]] = r1; } return true; }
// deviation entries of a sequence of identities (0, 1, 2, ... when in order); returns the number of inversions or -1
static int ddecode(const int *idn, int n, int type, int *ent, int &nent) { int inv = 0;
    for (int x = 0; x < n; ) { if (idn[x] == x) { x++; continue; }
        if (x + 1 < n && idn[x] == x + 1 && idn[x + 1] == x) { if (nent >= 2) return -1; ent[nent++] = dent(type, x, 1); inv += 1; x += 2; continue; }
        if (x + 2 < n && idn[x] == x + 1 && idn[x + 1] == x + 2 && idn[x + 2] == x) { if (nent >= 2) return -1; ent[nent++] = dent(type, x, 2); inv += 2; x += 3; continue; }
        if (x + 2 < n && idn[x] == x + 2 && idn[x + 1] == x && idn[x + 2] == x + 1) { if (nent >= 2) return -1; ent[nent++] = dent(type, x, 3); inv += 2; x += 3; continue; }
        return -1; }
    return inv; }
struct Edge2 { std::string to; u64 d; int cost; };
static std::unordered_map<std::string, std::vector<Edge2> > GCACHE2; static size_t GCAP2 = 8000000; static int GMAX2 = -1;      // at most this many cached searches (PROF_GCAP)
// classification of an arrangement: is it a state (no right-mover beyond its place, at most DIRT same-type pairs out of
// order, of the shapes above)?  If so: its pattern progress pp (r characters) and its code.
static thread_local int CLR = 0;
static bool classify(const Zone &z, const int *b, int m, const int *tyr, const int *rowofrank, const int *lidx, char *pp, u64 &dc) {
    int r = z.r; int ll = -1; int idR[16], idL[32], nR = 0, nL = 0;
    for (int i = 0; i < m; i++) { int rk = b[i]; if (tyr[rk] == 1) { if (rk > ll) ll = rk; idL[nL++] = lidx[rk]; } else { if (rk < ll) { CLR = 1; return false; } idR[nR++] = z.inv[rowofrank[rk]]; } }      // a left-mover with a larger rank before a right-mover: no state
    int ent[2], nent = 0; int i1 = ddecode(idR, nR, 0, ent, nent); if (i1 < 0) { CLR = 2; return false; } int i2 = ddecode(idL, nL, 1, ent, nent); if (i2 < 0) { CLR = 3; return false; } if (i1 + i2 > DIRT) { CLR = 4; return false; }
    if (DEVMASK) {      // test switch: which deviations a state may have: 1 = swap of right-movers, 2 = swap of left-movers, 4 = rotation of right-movers, 8 = rotation of left-movers
        for (int t = 0; t < nent; t++) { int e = ent[t]; int sh = e & 3, ty = (e >> 7) & 1; int bit = sh == 1 ? (ty == 0 ? 1 : 2) : (ty == 0 ? 4 : 8); if (!(DEVMASK & bit)) return false; } }
    if (BONDONLY) {      // bit 0: swapped bonds of right-movers; bit 1: swapped bonds of left-movers (two neighbours that the same rows of the zone pass)
        for (int t = 0; t < nent; t++) { int e = ent[t]; int x = (e >> 2) & 31, sh = e & 3, ty = (e >> 7) & 1;
            if (sh != 1) {      // bit 2: three right-movers in a rotated order, two of them a bond
                if (!(BONDONLY & 4) || ty != 0 || x + 2 >= z.r) return false;
                bool b1 = z.g[x] == 0 && z.c[x] == z.c[x + 1], b2 = z.g[x + 1] == 0 && z.c[x + 1] == z.c[x + 2]; if (!b1 && !b2) return false; continue; }
            if (ty == 0) { if (!(BONDONLY & 1)) return false; if (x + 1 >= z.r || z.g[x] != 0 || z.c[x] != z.c[x + 1]) return false; }
            else { if (!(BONDONLY & 26)) return false; int j = x + 1;      // bit 1: the same rows pass both; bit 3: only no right-mover between them at the start;
                // bit 4: a right-mover stood between them at the start (and bit 5: exactly one, whose row k has BONDONLY-selected cells)
                if (BONDONLY & 16) { bool between = false; for (int k = 0; k < z.r; k++) if (z.G[k] == j) { int cells = z.c[k]; int gl = k > 0 ? z.g[k - 1] : 9, gr = z.g[k];
                        if ((BONDONLY & 32) && cells != TT - 2) continue; if ((BONDONLY & 64) && cells != TT - 1) continue;      // the row between them skips 2 (bit 5) or 1 (bit 6)
                        if ((BONDONLY & 128) && !(gl == 1 && gr >= 1)) continue;      // bit 7: exactly one left-mover on its left
                        between = true; } if (!between) return false; }
                else for (int k = 0; k < z.r; k++) { if (z.G[k] == j) return false; if (!(BONDONLY & 8) && z.G[k] + z.c[k] == j) return false; } } } }
    int cl = 0, kk = 0; for (int i = 0; i < m; i++) { if (tyr[b[i]] == 1) cl++; else { int row = z.ord[kk]; int v = cl - z.G[row]; if (v < 0 || v > z.c[row]) { CLR = 5; return false; } pp[row] = (char)(48 + v); kk++; } }
    (void)r;
    dc = dpack(nent > 0 ? ent[0] : 0, nent > 1 ? ent[1] : 0); return true; }
// the macro table as arrays: for a window of w tokens with the type mask B (bit j = token j is a right-mover): (mask after, cost)
static std::vector<std::pair<int, int> > MT[7][64];
// gadgets from a state (progress p, code dc): sequences of at most GM monotone moves that end in a state and pass
// through no other state; and the macro edges
static const std::vector<Edge2> &gadgets2(const Zone &z, const int *p, u64 dc) {
    std::string key;
    if (GCAP2 > 0) { key.reserve(3 * z.r + 3); for (int k = 0; k < z.r; k++) { key += (char)(48 + z.c[k]); key += (char)(48 + z.g[k]); key += (char)(48 + p[k]); } key += (char)126; key += (char)(1 + (dc & 255)); key += (char)(1 + ((dc >> 8) & 255));
        const std::vector<Edge2> *hit = 0;
#pragma omp critical(g2cache)
        { auto it = GCACHE2.find(key); if (it != GCACHE2.end()) hit = &it->second; }
        if (hit) return *hit; }
    std::vector<Edge2> out; long long mynodes = 0;
    auto finish = [&]() -> const std::vector<Edge2> & { const std::vector<Edge2> *res = 0;
        if (GCAP2 > 0) {
#pragma omp critical(g2cache)
            { auto it2 = GCACHE2.find(key); if (it2 != GCACHE2.end()) res = &it2->second; else if (GCACHE2.size() < GCAP2) { std::vector<Edge2> &v = GCACHE2[key]; v.swap(out); res = &v; } }
        }
#pragma omp atomic
        gcalls += 1;
#pragma omp atomic
        gnodes += mynodes;
        if (res) return *res;
        static thread_local std::vector<Edge2> tl; tl.swap(out); return tl; };      // not cached: valid until the next call of this thread
    int r = z.r;
    if (!CROSS) {for (int k = 0; k + 1 < r; k++) { if (z.G[k] + p[k] > z.G[k + 1] + p[k + 1] || z.G[k] + z.c[k] > z.G[k + 1] + z.c[k + 1]) return finish(); } }
    else { for (int t = 0; t + 1 < r; t++) { int k1 = z.ord[t], k2 = z.ord[t + 1]; if (z.G[k1] + p[k1] > z.G[k2] + p[k2]) return finish(); } }
    for (int k = 0; k < r; k++) { if (p[k] > z.c[k] || z.G[k] + z.c[k] > z.NL) return finish(); }
    int a0[48], tyr[48], rowofrank[48]; int m = build(z, p, a0, tyr, rowofrank); if (m > 24) { return finish(); }
    int lidx[48]; { int c = 0; for (int rk = 0; rk < m; rk++) lidx[rk] = tyr[rk] == 1 ? c++ : -1; }
    { int posR[16], posL[32], nR = 0, nL = 0; for (int i = 0; i < m; i++) { if (tyr[a0[i]] == 0) posR[nR++] = i; else posL[nL++] = i; }
        for (int t = 0; t < 2; t++) { int e = (int)((dc >> (8 * t)) & 255); if (!e) continue; if (!((e >> 7) ? dapply(a0, posL, nL, e) : dapply(a0, posR, nR, e))) return finish(); } }
    // results: (pattern, code) -> least cost
    struct Res { char pp[12]; u64 d; int cost; }; std::vector<Res> res; res.reserve(64);
    auto add = [&](const char *pp, u64 d, int cost) { for (size_t i = 0; i < res.size(); i++) if (res[i].d == d && memcmp(res[i].pp, pp, r) == 0) { if (cost < res[i].cost) res[i].cost = cost; return; } Res x; memcpy(x.pp, pp, r); x.d = d; x.cost = cost; res.push_back(x); };
    const int GM = GMAX2 > 0 ? GMAX2 : GMAX;
    std::unordered_map<A2, int, A2H> seen; if (GM > 1) seen[packarr(a0, m)] = 0;
    std::vector<std::vector<int> > layer, next; { std::vector<int> st(a0, a0 + m); st.push_back(100); st.push_back(-100); layer.push_back(st); }
    for (int d = 1; d <= GM && !layer.empty(); d++) { next.clear();
        for (size_t t = 0; t < layer.size(); t++) { const int *a = layer[t].data(); int slo = layer[t][m], shi = layer[t][m + 1];
            for (int q = 0; q + 3 < m; q++) for (int dir = 0; dir < 2; dir++) {
                if (CONN >= 0 && shi >= slo && (q > shi + CONN || q + 3 < slo - CONN)) continue;
                int dl = 0;
                if (dir == 0) { for (int i = 1; i <= 3; i++) dl += (a[q + i] < a[q]) ? -1 : 1; } else { for (int i = 0; i <= 2; i++) dl += (a[q + i] > a[q + 3]) ? -1 : 1; }
                if (dl != -3 && dl != -1) continue;
                int b[48]; memcpy(b, a, sizeof(int) * m);
                if (dir == 0) { int x = b[q]; b[q] = b[q + 1]; b[q + 1] = b[q + 2]; b[q + 2] = b[q + 3]; b[q + 3] = x; } else { int x = b[q + 3]; b[q + 3] = b[q + 2]; b[q + 2] = b[q + 1]; b[q + 1] = b[q]; b[q] = x; }
                if (GM > 1) { A2 kk = packarr(b, m); if (seen.count(kk)) { continue; } seen[kk] = d; }
                mynodes += 1;
                char pp[12]; u64 d2;
                if (classify(z, b, m, tyr, rowofrank, lidx, pp, d2)) add(pp, d2, d);
                else if (d < GM) { std::vector<int> st(b, b + m); st.push_back(std::min(slo, q)); st.push_back(std::max(shi, q + 3)); next.push_back(st); }
            } }
        layer.swap(next); }
    if (!MACRO.empty()) { int tb[48]; for (int i = 0; i < m; i++) tb[i] = tyr[a0[i]] == 0 ? 1 : 0;
        for (int w = 2; w <= MACW && w <= m; w++) for (int o = 0; o + w <= m; o++) { int mask = 0; for (int j = 0; j < w; j++) mask |= tb[o + j] << j; const std::vector<std::pair<int, int> > &lst = MT[w][mask]; if (lst.empty()) continue;
            int rt[8], lt[8], nr = 0, nl = 0; for (int j = 0; j < w; j++) { if (tb[o + j]) rt[nr++] = a0[o + j]; else lt[nl++] = a0[o + j]; }
            for (const auto &mc : lst) { if (mc.second > MACMAX || mc.second < MACMIN) continue; int b[48]; memcpy(b, a0, sizeof(int) * m);
                int ir = 0, il = 0; for (int j = 0; j < w; j++) b[o + j] = ((mc.first >> j) & 1) ? rt[ir++] : lt[il++];
                char pp[12]; u64 d2; if (!classify(z, b, m, tyr, rowofrank, lidx, pp, d2)) continue;
                add(pp, d2, mc.second); } } }
    for (size_t i = 0; i < res.size(); i++) out.push_back(Edge2{ std::string(res[i].pp, r), res[i].d, res[i].cost });
    return finish();
}
// may the last r - rr rows be dropped from a state with the code dc?  (no entry may touch a dropped token)
static bool dropok(const Zone &z, int rr, u64 dc) { if (!dc) return true; int NL2 = rr > 0 ? z.G[rr - 1] + z.c[rr - 1] : 0; if (CROSS) { NL2 = 0; for (int k = 0; k < rr; k++) NL2 = std::max(NL2, z.G[k] + z.c[k]); }
    for (int t = 0; t < 2; t++) { int e = (int)((dc >> (8 * t)) & 255); if (!e) continue; int x = (e >> 2) & 31, top = x + ((e & 3) == 1 ? 1 : 2);
        if (e >> 7) { if (top >= NL2) return false; } else { if (top >= rr) return false; } }
    return true; }
// the code after a new row with g left-movers has been put on the left
static bool dshift(u64 dc, int g, u64 &out) { int ent[2]; for (int t = 0; t < 2; t++) { int e = (int)((dc >> (8 * t)) & 255); if (e) { int x = (e >> 2) & 31; x += (e >> 7) ? g : 1; if (x + 2 > 31) return false; e = (e & 0x83) | (x << 2); } ent[t] = e; } out = dpack(ent[0], ent[1]); return true; }
// closure of a function under the gadgets of the zones of its states; complete rows at the right end are dropped
static void closure(Func &f, const int *ctx, int nctx, int cap) {
    std::vector<std::vector<u128> > bucket(cap + 1);
    for (auto &e : f) bucket[e.second].push_back(e.first);
    for (int v = cap; v >= MC; v--) for (size_t t = 0; t < bucket[v].size(); t++) { u128 k = bucket[v][t]; auto it = f.find(k); if (it == f.end() || it->second != v) continue;
        int p[12], tr[12]; int r = sunkey(k, p, tr); if (r == 0 || r > nctx) continue;
        Zone z; zone_of(ctx, r, tr, z);
        if (DIRT > 0) { const std::vector<Edge2> &ed2 = gadgets2(z, p, dirtof(k));
            for (const Edge2 &e : ed2) { int nv = v - MC * e.cost; if (nv < 0) continue; int q[12]; for (int i = 0; i < r; i++) q[i] = e.to[i] - 48;
                int rr = r; if (!CROSS) { while (rr > 0 && q[rr - 1] == z.c[rr - 1] && !(rr == 1 && tr[0] >= 0) && dropok(z, rr - 1, e.d)) rr--; }
                else { int mk = 1 << 30; for (int cand = r - 1; cand >= 0; cand--) { if (q[cand] != z.c[cand] || (cand == 0 && tr[0] >= 0)) break; mk = std::min(mk, zkey(z, cand));
                        bool okd = true; for (int k2 = 0; k2 < cand; k2++) if (zkey(z, k2) > mk) { okd = false; break; } if (okd && dropok(z, cand, e.d)) rr = cand; } }
                u128 nk = withdirt(skey(rr, q, tr), e.d); auto it2 = f.find(nk); if (it2 == f.end() || it2->second < nv) { f[nk] = nv; bucket[nv].push_back(nk); } }
            continue; }
        const std::vector<Edge> &ed = gadgets(z, p);
        for (const Edge &e : ed) { int nv = v - MC * e.cost; if (nv < 0) continue; int q[12]; for (int i = 0; i < r; i++) q[i] = e.to[i] - 48;
            int rr = r; while (rr > 0 && q[rr - 1] == z.c[rr - 1] && !(rr == 1 && tr[0] >= 0)) rr--;
            u128 nk = skey(rr, q, tr); auto it2 = f.find(nk); if (it2 == f.end() || it2->second < nv) { f[nk] = nv; bucket[nv].push_back(nk); } } }
}
// least number of moves between two progress vectors of one zone (by gadgets), -1 if none within LIMIT moves
static std::unordered_map<std::string, std::vector<std::pair<std::string, int> > > PCACHE; static size_t TCAP = 3000000; static long long tclears = 0;
static const std::vector<std::pair<std::string, int> > &paths_from(const Zone &z, const int *p0) {
    std::string key; for (int k = 0; k < z.r; k++) { key += (char)(48 + z.c[k]); key += (char)(48 + z.g[k]); key += (char)(48 + p0[k]); }
    { const std::vector<std::pair<std::string, int> > *hit = 0; omp_set_lock(&PLOCK); auto it = PCACHE.find(key); if (it != PCACHE.end()) hit = &it->second; omp_unset_lock(&PLOCK); if (hit) return *hit; }
    std::vector<std::pair<std::string, int> > out;
    const int LIMIT = 16; std::map<std::string, int> dist; std::string s0(z.r, '0'); for (int k = 0; k < z.r; k++) s0[k] = (char)(48 + p0[k]);
    std::vector<std::vector<std::string> > bucket(LIMIT + 1); dist[s0] = 0; bucket[0].push_back(s0);
    for (int d = 0; d <= LIMIT; d++) for (size_t t = 0; t < bucket[d].size(); t++) { std::string s = bucket[d][t]; if (dist[s] != d) continue;
        int p[12]; for (int k = 0; k < z.r; k++) p[k] = s[k] - 48;
        const std::vector<Edge> &ed = gadgets(z, p, FRONTSAFE != 0);
        for (const Edge &e : ed) { int nd = d + e.cost; if (nd > LIMIT) continue; auto it2 = dist.find(e.to); if (it2 == dist.end() || it2->second > nd) { dist[e.to] = nd; bucket[nd].push_back(e.to); } } }
    for (auto &e : dist) out.push_back(e);
    { omp_set_lock(&PLOCK); auto it2 = PCACHE.find(key); const std::vector<std::pair<std::string, int> > *res; if (it2 == PCACHE.end()) { std::vector<std::pair<std::string, int> > &v = PCACHE[key]; v.swap(out); res = &v; } else res = &it2->second; omp_unset_lock(&PLOCK); return *res; }
}
// optional restriction of the language: only words all of whose factors of FK letters (in ring order, the newest
// letter first) are in a given list (PROF_FACTORS); shorter beginnings must be parts of listed factors
#include <set>
static std::set<std::string> FACT, FACTSUB; static int FK = 0;
static bool tight0(const int *ctx, int nctx, int l);
static bool tight(const int *ctx, int nctx, int l) {
    if (!tight0(ctx, nctx, l)) return false;
    if (FK == 0) return true;
    std::string w; w += (char)(48 + l); for (int i = 0; i < nctx && (int)w.size() < FK; i++) w += (char)(48 + ctx[i]);
    return (int)w.size() == FK ? FACT.count(w) > 0 : FACTSUB.count(w) > 0;
}
static bool tight0(const int *ctx, int nctx, int l) {
    int h = LH(l), g = LG(l); if (!((ALPHA >> l) & 1)) return false; if (nctx == 0) return true;
    int hp = LH(ctx[0]); if (!(g <= hp && (hp <= g + h || CROSS == 1))) return false;
    if (nctx >= 2 && !BLOCKS) { int g0 = LG(ctx[0]), h0 = LH(ctx[0]), h1 = LH(ctx[1]); if (g0 == 0 && h0 == h1 && g == 0 && h == h0) return false; }
    return true;
}
// front states: index of (x, y, a, b)
static const int NOV = -128;      // no value
static int VB = 0;                 // a front may be in debt by at most VB (its moves are paid in advance, PROF_VLOAN)
static const int VA = 5, NV = NL * NL * VA * VA, NV1 = NL * VA * VA;      // steps a, b of a front: 0 .. VA - 1
static inline int vidx(int x, int y, int a, int b) { return ((x * NL + y) * VA + a) * VA + b; }
static inline int widx(int x, int a, int b) { return (x * VA + a) * VA + b; }
// compact form of a function: its states sorted by key (11 bytes each); kept nodes hold this form and an empty map
#pragma pack(push, 1)
struct ST { u64 lo; unsigned short hi; signed char cr; };
#pragma pack(pop)
struct Node { Func f; std::vector<ST> fv; signed char V[NV]; signed char V1[NV1]; std::vector<int> ctx; int parent, letter, depth, tag; int nst = 0, bestc = 0; u64 bloom = 0; };
static void compact(Node &nd) { nd.fv.clear(); nd.fv.reserve(nd.f.size()); for (auto &e : nd.f) { ST x; x.lo = (u64)e.first; x.hi = (unsigned short)dirtof(e.first); x.cr = (signed char)e.second; nd.fv.push_back(x); }
    std::sort(nd.fv.begin(), nd.fv.end(), [](const ST &a, const ST &b) { return a.lo < b.lo || (a.lo == b.lo && a.hi < b.hi); }); Func().swap(nd.f); }
// signature of a function for quick rejection in the domination test: number of states, best credit, a filter of the keys
static void sig_of(Node &nd) { nd.nst = (int)nd.fv.size(); int b = -1000; u64 bl = 0; H128 hh; for (auto &x : nd.fv) { if (x.cr > b) b = x.cr; bl |= 1ULL << (hh(withdirt(x.lo, x.hi)) & 63); } nd.bestc = b; nd.bloom = bl; }
// coarse timers (seconds summed over threads): closure, rolling, deferring, domination   [TIMERS]
#include <chrono>
static double TM[4] = {0, 0, 0, 0};
static inline double nowsec() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline void tadd(int i, double t0) { double d = nowsec() - t0;
#pragma omp atomic
    TM[i] += d;
}
// one letter: from (f, V, V1, ctx) to the new node
static int DIRTBELOW = 0, DEEPCUT = 0, DEEPROW = 6;
static int GW = 0, XCRED = 0;
static void step(const Node &nd, int l, Node &out) {
    int CRL = CR + GW * (LG(l) - 1);
    if (CROSS == 1 && XCRED) { int cum = LG(l); for (size_t i = 0; i < nd.ctx.size(); i++) { if (cum + LC(nd.ctx[i]) < LC(l)) CRL += XCRED; cum += LG(nd.ctx[i]); if (cum >= LC(l)) break; } }
    double t0 = nowsec();
    const std::vector<int> &ctx0 = nd.ctx; int n0 = (int)ctx0.size();
    std::vector<int> ctx; ctx.push_back(l); for (int i = 0; i < n0 && (int)ctx.size() < RMAX + 1; i++) ctx.push_back(ctx0[i]);
    int n = (int)ctx.size(); out.ctx = ctx; out.f.clear();
    // standard states (from the map, or from the compact form of a kept node)
    Func tmpf; const Func *src = &nd.f; if (nd.f.empty() && !nd.fv.empty()) { tmpf.reserve(nd.fv.size() * 2); for (auto &x : nd.fv) tmpf[withdirt(x.lo, x.hi)] = x.cr; src = &tmpf; }
    for (auto &e : *src) { int p[12], tr[12]; int r = sunkey(e.first, p, tr);
        if (CROSS) { int rx = r, cum = LG(l); for (int i = 0; i < n0 && i < RMAX; i++) { int ci = (i < r && tr[i] >= 0 && tr[i] < 5) ? tr[i] : LC(ctx0[i]); if (cum + ci < LC(l) && i + 1 > rx) rx = i + 1; cum += LG(ctx0[i]); if (cum >= LC(l)) break; }
            for (int i = r; i < rx; i++) { p[i] = LC(ctx0[i]); tr[i] = -1; } r = rx; }
        if (r + 1 > RMAX || r + 1 > n) { if (getenv("PROF_DBG")) { fprintf(stderr, "drop %s: letter %d, rows %d, credit %d, p", "rows", l, r, (int)e.second); for (int i_ = 0; i_ < r; i_++) fprintf(stderr, " %d/%d", p[i_], tr[i_]); fprintf(stderr, "%c", 10); } continue; }
        if (r >= 1 && tr[0] >= 0 && LC(l) - LG(l) > tr[0]) { if (getenv("PROF_DBG")) { fprintf(stderr, "drop %s: letter %d, rows %d, credit %d, p", "truncroom", l, r, (int)e.second); for (int i_ = 0; i_ < r; i_++) fprintf(stderr, " %d/%d", p[i_], tr[i_]); fprintf(stderr, "%c", 10); } continue; }      // a truncated row leaves too little room
        int q[12], t2[12]; q[0] = 0; t2[0] = -1; for (int i = 0; i < r; i++) { q[i + 1] = p[i]; t2[i + 1] = tr[i]; }
        Zone z; zone_of(ctx.data(), r + 1, t2, z); if (z.NL + r + 1 > TW || z.NL + r + 1 > 24) { if (getenv("PROF_DBG")) { fprintf(stderr, "drop %s: letter %d, rows %d, credit %d, p", "zone", l, r, (int)e.second); for (int i_ = 0; i_ < r; i_++) fprintf(stderr, " %d/%d", p[i_], tr[i_]); fprintf(stderr, "%c", 10); } continue; }
        u64 dsh = 0;
        if (!CROSS) { if (dirtof(e.first) && !dshift(dirtof(e.first), LG(l), dsh)) continue; }
        else {
            // rows beyond which the new row may not end: truncated rows and walls
            bool room = true, mark = false; int endl = LC(l);
            { int cum = LG(l); for (int i = 0; i < r; i++) { if (tr[i] >= 0) { int lim = cum + (tr[i] < 5 ? tr[i] : LC(ctx0[i])); if (endl > lim) { room = false; break; } if (i == 0 && endl + OVMAX > lim) mark = true; } cum += LG(ctx0[i]); } }
            if (!room) { if (getenv("PROF_DBG")) { fprintf(stderr, "drop %s: letter %d, rows %d, credit %d, p", "wall", l, r, (int)e.second); for (int i_ = 0; i_ < r; i_++) fprintf(stderr, " %d/%d", p[i_], tr[i_]); fprintf(stderr, "%c", 10); } continue; }
            for (int i = 1; i <= r; i++) if (zkey(z, i) < zkey(z, 0)) mark = true;      // the new row overtakes
            if (CROSS == 1 && mark) t2[0] = 5;
            // the fresh arrangement, token by token (type, identity in the new zone), and its classification
            int seqT[48], seqI[48], ms = 0, oNL = 0; seqT[ms] = 0; seqI[ms] = 0; ms++;
            for (int j = 1; j <= LG(l); j++) { seqT[ms] = 1; seqI[ms] = j; ms++; }
            if (r > 0) { Zone zo; zone_of(ctx0.data(), r, tr, zo); oNL = zo.NL; int ao[48], tyo[48], rro[48]; int mo = build(zo, p, ao, tyo, rro); if (mo != zo.NL + r) { if (getenv("PROF_DBG")) { fprintf(stderr, "drop %s: letter %d, rows %d, credit %d, p", "build", l, r, (int)e.second); for (int i_ = 0; i_ < r; i_++) fprintf(stderr, " %d/%d", p[i_], tr[i_]); fprintf(stderr, "%c", 10); } continue; }
                int lix[48]; { int c = 0; for (int rk = 0; rk < mo; rk++) lix[rk] = tyo[rk] == 1 ? ++c : 0; }
                u64 dco = dirtof(e.first); if (dco) { int posR[16], posL[32], nR = 0, nL = 0; for (int i = 0; i < mo; i++) { if (tyo[ao[i]] == 0) posR[nR++] = i; else posL[nL++] = i; }
                    bool okk = true; for (int t = 0; t < 2; t++) { int en = (int)((dco >> (8 * t)) & 255); if (!en) continue; if (!((en >> 7) ? dapply(ao, posL, nL, en) : dapply(ao, posR, nR, en))) okk = false; } if (!okk) { if (getenv("PROF_DBG")) { fprintf(stderr, "drop %s: letter %d, rows %d, credit %d, p", "dirt", l, r, (int)e.second); for (int i_ = 0; i_ < r; i_++) fprintf(stderr, " %d/%d", p[i_], tr[i_]); fprintf(stderr, "%c", 10); } continue; } }
                for (int i = 0; i < mo; i++) { int rk = ao[i]; if (tyo[rk] == 1) { seqT[ms] = 1; seqI[ms] = lix[rk] + LG(l); } else { seqT[ms] = 0; seqI[ms] = rro[rk] + 1; } ms++; } }
            for (int j = LG(l) + oNL + 1; j <= z.NL; j++) { seqT[ms] = 1; seqI[ms] = j; ms++; }
            if (ms != z.NL + r + 1) { if (getenv("PROF_DBG")) { fprintf(stderr, "drop %s: letter %d, rows %d, credit %d, p", "count", l, r, (int)e.second); for (int i_ = 0; i_ < r; i_++) fprintf(stderr, " %d/%d", p[i_], tr[i_]); fprintf(stderr, "%c", 10); } continue; }
            int tyr[48], rowofrank[48], lidx[48], bb[48];
            auto rankL = [&](int j) { int c = j - 1; for (int k2 = 0; k2 <= r; k2++) if (zkey(z, k2) < 64 * j) c++; return c; };
            auto rankR = [&](int k1) { int c = std::min(z.NL, z.G[k1] + z.c[k1]); for (int k2 = 0; k2 <= r; k2++) if (zkey(z, k2) < zkey(z, k1)) c++; return c; };
            for (int j = 1; j <= z.NL; j++) tyr[rankL(j)] = 1;
            for (int k1 = 0; k1 <= r; k1++) { int rk = rankR(k1); tyr[rk] = 0; rowofrank[rk] = k1; }
            { int c = 0; for (int rk = 0; rk < ms; rk++) lidx[rk] = tyr[rk] == 1 ? c++ : -1; }
            for (int i = 0; i < ms; i++) bb[i] = seqT[i] ? rankL(seqI[i]) : rankR(seqI[i]);
            char pp[12]; u64 dc2 = 0; if (!classify(z, bb, ms, tyr, rowofrank, lidx, pp, dc2)) { if (getenv("PROF_DBG")) { fprintf(stderr, "drop classify%d: letter %d, rows %d, credit %d, seq", CLR, l, r, (int)e.second); for (int i_ = 0; i_ < ms; i_++) fprintf(stderr, " %c%d", seqT[i_] ? 76 : 82, seqI[i_]); fprintf(stderr, " ; ord"); for (int i_ = 0; i_ <= r; i_++) fprintf(stderr, " %d", z.ord[i_]); fprintf(stderr, " ; G+c"); for (int i_ = 0; i_ <= r; i_++) fprintf(stderr, " %d+%d", z.G[i_], z.c[i_]); fprintf(stderr, " ; p"); for (int i_ = 0; i_ < r; i_++) fprintf(stderr, " %d/%d", p[i_], tr[i_]); fprintf(stderr, "%c", 10); } continue; }
            for (int i = 0; i <= r; i++) q[i] = pp[i] - 48;
            dsh = dc2; }
        u128 k = withdirt(skey(r + 1, q, t2), dsh); int v = std::min(e.second + CRL, CMAX); auto it = out.f.find(k); if (it == out.f.end() || it->second < v) out.f[k] = v; }
    // launches: the letters y = ctx0[0] and x = l have been read
    if (n0 >= 1) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) { int v1 = nd.V1[widx(l, a, b)]; if (v1 == NOV) continue; if (v1 + CRL < 0) continue;
        if (a > LC(l) || b > LC(ctx0[0])) continue;
        int q[2] = { 0, 0 }, t2[2] = { a, b }; if (a == LC(l)) t2[0] = CROSS == 1 ? 5 : -1; if (b == LC(ctx0[0])) t2[1] = CROSS == 1 ? 5 : -1;
        u128 k = skey(2, q, t2); int v = std::min(v1 + CRL, CMAX); auto it = out.f.find(k); if (it == out.f.end() || it->second < v) out.f[k] = v; }
    closure(out.f, ctx.data(), n, CMAX);
    tadd(0, t0);
    // optional pruning of the strategy (sound: it only removes options): states far below the best, or all but the best TOPN
    // (the score of a state is its credit minus the steps that its rows still have to make)
    if (BAND >= 0 || TOPN >= 0) { auto score = [&](u128 k, int c) { int p[12], tr[12]; int r = sunkey(k, p, tr); int sc = c; for (int i = 0; i < r; i++) sc -= ((tr[i] >= 0 && tr[i] < 5) ? tr[i] : LC(ctx[i])) - p[i]; return sc; };
        int best = -1; for (auto &e : out.f) best = std::max(best, score(e.first, e.second));
        if (BAND >= 0) for (auto it = out.f.begin(); it != out.f.end(); ) { if (score(it->first, it->second) < best - BAND) it = out.f.erase(it); else ++it; }
        if (TOPN >= 0 && (int)out.f.size() > TOPN) { std::vector<std::pair<int, u128> > v; for (auto &e : out.f) v.push_back(std::make_pair(-score(e.first, e.second), e.first)); std::sort(v.begin(), v.end()); for (size_t i = TOPN; i < v.size(); i++) out.f.erase(v[i].second); } }
    // V1: sigma with y = l confirmed
    for (int i = 0; i < NV1; i++) out.V1[i] = NOV;
    for (int x = 0; x < NL; x++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) { int v = nd.V[vidx(x, l, a, b)]; if (v != NOV) out.V1[widx(x, a, b)] = (signed char)std::min(v + CRL, CMAX); }
    // V: the front one row further left
    for (int i = 0; i < NV; i++) out.V[i] = NOV;
    if (DEFER < 0) return;
    for (int y = 0; y < NL; y++) { if (!((ALPHA >> y) & 1)) continue; if (!(LG(y) <= LH(l) && LH(l) <= LG(y) + LH(y))) continue;      // y stands on the left of l
        for (int x = 0; x < NL; x++) { if (!((ALPHA >> x) & 1)) continue; if (!(LG(x) <= LH(y) && LH(y) <= LG(x) + LH(x))) continue;
            double t1 = nowsec();
            // (1) rolling: rows x, y, l and up to two rows on the right of l (fresh, never touched)
            bool any = false; for (int a = 0; a < VA && !any; a++) for (int b = 0; b < VA; b++) if (nd.V[vidx(y, l, a, b)] != NOV) { any = true; break; }
            if (any) { Zone z; z.r = 3 + std::min(2, n0); z.c[0] = LC(x); z.g[0] = LG(x); z.c[1] = LC(y); z.g[1] = LG(y); z.c[2] = LC(l); z.g[2] = LG(l); for (int i = 0; i < std::min(2, n0); i++) { z.c[3 + i] = LC(ctx0[i]); z.g[3 + i] = LG(ctx0[i]); } set_zone(z);
                for (int a1 = 0; a1 <= std::min(VA - 1, LG(x) + LG(y)); a1++) for (int b1 = 0; b1 <= LG(y); b1++) { if (a1 > LG(x) + b1) continue; int p0[12] = { a1, b1, 0, 0, 0 };
                    const std::vector<std::pair<std::string, int> > &ps = paths_from(z, p0); int best = -1000;
                    for (auto &pr : ps) { const std::string &s = pr.first; if (s[0] - 48 != z.c[0]) continue; bool rest0 = true; for (int i = 3; i < z.r; i++) if (s[i] != '0') rest0 = false; if (!rest0) continue;
                        int a = s[1] - 48, b = s[2] - 48; if (a > VA - 1 || b > VA - 1) continue; int v = nd.V[vidx(y, l, a, b)]; if (v == NOV) continue; int nv = v - MC * pr.second; if (nv > best) best = nv; }
                    if (best + CRL >= -VB) { int id = vidx(x, y, a1, b1); int v = std::min(best + CRL, CMAX); if (v > out.V[id]) out.V[id] = (signed char)v; } } }
            tadd(1, t1); double t2 = nowsec();
            // (2) deferring from the standard states of the new function with at most DEFER rows
            for (auto &e : out.f) { if (dirtof(e.first)) continue; int p[12], tr[12]; int r = sunkey(e.first, p, tr); if (r > DEFER) continue;
                Zone z; z.r = r + 2; z.c[0] = LC(x); z.g[0] = LG(x); z.c[1] = LC(y); z.g[1] = LG(y); for (int i = 0; i < r; i++) { z.g[2 + i] = LG(ctx[i]); z.c[2 + i] = (tr[i] >= 0 && tr[i] < 5) ? tr[i] : LC(ctx[i]); } set_zone(z); if (z.NL + z.r > 24) continue;
                for (int a1 = 0; a1 <= VA - 1; a1++) for (int b1 = 0; b1 <= LG(y); b1++) { if (a1 > LG(x) + b1 || a1 > z.c[0] || b1 > z.c[1]) continue; if (a1 == 0 && b1 == 0) continue;
                    int p0[12]; p0[0] = a1; p0[1] = b1; for (int i = 0; i < r; i++) p0[2 + i] = p[i];
                    const std::vector<std::pair<std::string, int> > &ps = paths_from(z, p0);
                    for (auto &pr : ps) { bool done = true; for (int i = 0; i < z.r; i++) if (pr.first[i] - 48 != z.c[i]) { done = false; break; } if (!done) continue;
                        int nv = e.second - MC * pr.second; if (nv < -VB) continue; int id = vidx(x, y, a1, b1); if (nv > out.V[id]) out.V[id] = (signed char)std::min(nv, CMAX); } } }
            tadd(2, t2);
        } }
    if (DEEPCUT > 0) {      // states with many rows are kept only when their credit is close to the best one (dropping states is sound)
        int bb = NOV; for (auto &e : out.f) if (e.second > bb) bb = e.second;
        for (auto it = out.f.begin(); it != out.f.end(); ) { int r = (int)((u64)it->first & 15); if (r >= DEEPROW && it->second < bb - DEEPCUT * (11 - r)) it = out.f.erase(it); else ++it; } }
    if (DIRTBELOW > 0 && DIRT > 0) { int bc = NOV; for (auto &e : out.f) if (!dirtof(e.first) && e.second > bc) bc = e.second;
        if (bc >= DIRTBELOW) { for (auto it = out.f.begin(); it != out.f.end(); ) { if (dirtof(it->first)) it = out.f.erase(it); else ++it; } } }
}
static std::string wordstr(const std::vector<int> &w) { std::string s; for (int l : w) { char b[8]; snprintf(b, sizeof b, "%d;%d ", LH(l), LG(l)); s += b; } return s; }
int main(int argc, char **argv) {
    omp_init_lock(&GLOCK); omp_init_lock(&PLOCK);
    if (getenv("SEG_T")) TT = atoi(getenv("SEG_T"));
    if (getenv("PROF_ALPHA")) ALPHA = atoi(getenv("PROF_ALPHA"));
    if (getenv("PROF_CROSS")) CROSS = atoi(getenv("PROF_CROSS"));
    if (getenv("PROF_FRONTSAFE")) FRONTSAFE = atoi(getenv("PROF_FRONTSAFE"));
    if (getenv("PROF_BLOCKS")) BLOCKS = atoi(getenv("PROF_BLOCKS"));
    if (ALPHA >> 6) OVMAX = 2;
    if (getenv("PROF_TCAP")) TCAP = (size_t)atoll(getenv("PROF_TCAP"));
    if (getenv("PROF_BONDONLY")) BONDONLY = atoi(getenv("PROF_BONDONLY"));
    if (getenv("PROF_DEVMASK")) DEVMASK = atoi(getenv("PROF_DEVMASK"));
    if (getenv("PROF_GW")) GW = atoi(getenv("PROF_GW"));
    if (getenv("PROF_XCRED")) XCRED = atoi(getenv("PROF_XCRED"));
    if (getenv("PROF_DIRTBELOW")) DIRTBELOW = atoi(getenv("PROF_DIRTBELOW"));
    if (getenv("PROF_DEEPCUT")) DEEPCUT = atoi(getenv("PROF_DEEPCUT"));
    if (getenv("PROF_DEEPROW")) DEEPROW = atoi(getenv("PROF_DEEPROW"));
    if (getenv("PROF_ROWS")) RMAX = std::min(10, atoi(getenv("PROF_ROWS")));
    if (getenv("PROF_CONN")) CONN = atoi(getenv("PROF_CONN"));
    if (getenv("PROF_MINDEP")) MINDEP = atoi(getenv("PROF_MINDEP"));
    if (getenv("PROF_DEFER")) DEFER = atoi(getenv("PROF_DEFER"));
    if (getenv("PROF_TAGS")) TAGS = atoi(getenv("PROF_TAGS"));
    if (getenv("PROF_FACTORS")) { FILE *ff = fopen(getenv("PROF_FACTORS"), "r"); if (!ff) { fprintf(stderr, "cannot read the list of factors%c", 10); return 1; } char fb[64];
        while (fscanf(ff, "%63s", fb) == 1) { std::string w(fb); FK = (int)w.size(); FACT.insert(w); for (size_t i = 0; i < w.size(); i++) for (size_t len = 1; i + len <= w.size(); len++) FACTSUB.insert(w.substr(i, len)); }
        fclose(ff); fprintf(stderr, "factors: %zu of length %d%c", FACT.size(), FK, 10); if (MINDEP < FK - 1 && !getenv("PROF_FACTLOOSE")) MINDEP = FK - 1; }      // PROF_FACTLOOSE: keep short contexts; a short context then allows every letter that some listed window allows (a larger language, still sound)
    if (getenv("PROF_DIRT")) DIRT = atoi(getenv("PROF_DIRT"));
    if (getenv("PROF_GCAP")) GCAP2 = (size_t)atoll(getenv("PROF_GCAP"));
    if (getenv("PROF_GMAX2")) GMAX2 = atoi(getenv("PROF_GMAX2"));      // gadget length of the search with open pairs
    if (getenv("PROF_VLOAN")) VB = atoi(getenv("PROF_VLOAN"));
    if (getenv("PROF_MACMAX")) MACMAX = atoi(getenv("PROF_MACMAX"));
    if (getenv("PROF_MACW")) MACW = atoi(getenv("PROF_MACW"));
    if (getenv("PROF_MACMIN")) MACMIN = atoi(getenv("PROF_MACMIN"));
    if (getenv("PROF_MACRO")) { FILE *fm = fopen(getenv("PROF_MACRO"), "r"); if (!fm) { fprintf(stderr, "cannot read the macro table%c", 10); return 1; } int w, c; char sb[16], sa[16]; int cnt = 0;
        while (fscanf(fm, "%d %15s %15s %d", &w, sb, sa, &c) == 4) { MACRO[sb].push_back(std::make_pair(std::string(sa), c)); cnt++; int mb = 0, ma = 0; for (int j = 0; j < w; j++) { if (sb[j] == 49) mb |= 1 << j; if (sa[j] == 49) ma |= 1 << j; } if (w <= 6) MT[w][mb].push_back(std::make_pair(ma, c)); } fclose(fm); fprintf(stderr, "macro table: %d entries%c", cnt, 10); }
    if (getenv("PROF_BAND")) BAND = atoi(getenv("PROF_BAND"));
    if (getenv("PROF_TOPN")) TOPN = atoi(getenv("PROF_TOPN"));
    if (getenv("PROF_RATES")) {      // all tight periodic words up to the given period: change of the best credit over the second half
        if (argc < 6) { fprintf(stderr, "usage: PROF_RATES=maxperiod profauto7 TW GMAX CR CMAX C0 [minletters=24]%c", 10); return 1; }
        TW = atoi(argv[1]); GMAX = atoi(argv[2]); CR = atoi(argv[3]); CMAX = atoi(argv[4]); C0 = atoi(argv[5]); int minlet = argc > 6 ? atoi(argv[6]) : 24; int maxP = atoi(getenv("PROF_RATES"));
        std::vector<std::vector<int> > words;
        for (int P = 1; P <= maxP; P++) { std::vector<int> w(P, 0); long long tot = 1; for (int i = 0; i < P; i++) tot *= NL;
            for (long long code = 0; code < tot; code++) { long long c = code; bool ok = true; for (int i = 0; i < P; i++) { w[i] = (int)(c % NL); c /= NL; if (!((ALPHA >> w[i]) & 1)) ok = false; } if (!ok) continue;
                for (int i = 0; i < P && ok; i++) { int prev = w[(i + P - 1) % P], l = w[i]; if (!(LG(l) <= LH(prev) && LH(prev) <= LG(l) + LH(l))) ok = false; } if (!ok) continue;
                bool canon = true; for (int sft = 1; sft < P && canon; sft++) { int cmp = 0; for (int i = 0; i < P; i++) { int x = w[(i + sft) % P]; if (x != w[i]) { cmp = x < w[i] ? -1 : 1; break; } } if (cmp < 0) canon = false; if (cmp == 0) canon = false; }
                if (canon) words.push_back(w); } }
        printf("periodic words up to period %d: %zu; zone %d, %d for a letter, cap %d, start %d%c", maxP, words.size(), TW, CR, CMAX, C0, 10); fflush(stdout);
        std::vector<int> d1(words.size(), 0), d2(words.size(), 0), dead(words.size(), 0);
        #pragma omp parallel for schedule(dynamic, 1)
        for (long long wi = 0; wi < (long long)words.size(); wi++) { const std::vector<int> &w = words[wi]; int P = (int)w.size(); int k1 = (minlet + P - 1) / P; int n1 = k1 * P, n2 = 2 * n1;
            Node cur; cur.f[0] = C0; for (int i = 0; i < NV; i++) cur.V[i] = NOV; for (int i = 0; i < NV1; i++) cur.V1[i] = NOV; int b1 = -1, bmid = -1;
            for (int t = 0; t < n2; t++) { Node nx; step(cur, w[t % P], nx); b1 = NOV; for (auto &e : nx.f) if (e.second > b1) b1 = e.second; for (int i = 0; i < NV; i++) if (nx.V[i] > b1) b1 = nx.V[i]; for (int i = 0; i < NV1; i++) if (nx.V1[i] > b1) b1 = nx.V1[i];
                if (b1 == NOV) { dead[wi] = t + 1; break; } if (t + 1 == n1) bmid = b1; cur = nx; }
            d1[wi] = bmid; d2[wi] = b1; }
        int nneg = 0, nzero = 0; for (size_t wi = 0; wi < words.size(); wi++) { int P = (int)words[wi].size(); int k1 = (minlet + P - 1) / P; int dl = d2[wi] - d1[wi];
            if (dead[wi] || dl <= 0) { if (dead[wi] || dl < 0) nneg++; else nzero++; printf("%s ", dead[wi] ? "DEAD" : (dl < 0 ? "LOSES" : "zero")); for (int x : words[wi]) printf("%d", x); printf("  period %d, credit after %d letters %d, after %d letters %d%c", P, k1 * P, d1[wi], 2 * k1 * P, d2[wi], 10); } }
        printf("words that lose credit: %d, words with no gain: %d, of %zu%c", nneg, nzero, words.size(), 10); return 0;
    }
    if (getenv("PROF_WORD")) {
        if (argc < 3) { fprintf(stderr, "usage: PROF_WORD=digits profauto7 TW GMAX%c", 10); return 1; }
        TW = atoi(argv[1]); GMAX = atoi(argv[2]); std::vector<int> word; for (const char *c = getenv("PROF_WORD"); *c; c++) word.push_back(*c - 48);
        if (argc >= 6) {      // the credit game on this word: best credit and number of states after each letter
            CR = atoi(argv[3]); CMAX = atoi(argv[4]); C0 = atoi(argv[5]); Node cur; cur.f[0] = C0; for (int i = 0; i < NV; i++) cur.V[i] = NOV; for (int i = 0; i < NV1; i++) cur.V1[i] = NOV;
            printf("credit game: zone %d, %d for a letter, cap %d, start %d; best credit (ordinary states / deferred values) after each letter:", TW, CR, CMAX, C0);
            FILE *wfo = getenv("PROF_WDUMP") ? fopen(getenv("PROF_WDUMP"), "w") : 0; int wtag = 0;      // the functions of this word, in the format of PROF_DUMP
            for (size_t s = 0; s < word.size(); s++) { Node nx; step(cur, word[s], nx); int b1 = -1, b2 = NOV; for (auto &e : nx.f) if (e.second > b1) b1 = e.second; for (int i = 0; i < NV; i++) if (nx.V[i] > b2) b2 = nx.V[i]; for (int i = 0; i < NV1; i++) if (nx.V1[i] > b2) b2 = nx.V1[i];
                printf(" %d/%d", b1, b2 == NOV ? -99 : b2); if (b1 < 0 && b2 == NOV) { printf(" EMPTY at letter %zu", s + 1); break; } cur = nx; wtag = (wtag + LG(word[s])) % 3;
                if (wfo) { const Node &o = cur; fprintf(wfo, "%d ", wtag); for (int x : o.ctx) fprintf(wfo, "%d", x); fprintf(wfo, " %zu", s + 1);
                    for (auto &e : o.f) { int p[12], tr[12]; int r = sunkey(e.first, p, tr); fprintf(wfo, " "); if (r == 0) fprintf(wfo, "="); for (int i = 0; i < r; i++) { fprintf(wfo, "%d", p[i]); if (tr[i] >= 0) fprintf(wfo, "%d", tr[i]); else fprintf(wfo, "-"); } if (dirtof(e.first)) fprintf(wfo, "~%llx", dirtof(e.first)); fprintf(wfo, ":%d", e.second); }
                    for (int x = 0; x < NL; x++) for (int y = 0; y < NL; y++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) if (o.V[vidx(x, y, a, b)] != NOV) fprintf(wfo, " V%d%d%d%d:%d", x, y, a, b, (int)o.V[vidx(x, y, a, b)]);
                    for (int x = 0; x < NL; x++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) if (o.V1[widx(x, a, b)] != NOV) fprintf(wfo, " W%d%d%d:%d", x, a, b, (int)o.V1[widx(x, a, b)]);
                    fprintf(wfo, "%c", 10); } }
            if (wfo) fclose(wfo);
            printf("%c", 10); return 0; }
        CR = 0; MC = 1; CMAX = 120; int c0 = CMAX; Node cur; cur.f[0] = c0; for (int i = 0; i < NV; i++) cur.V[i] = NOV; for (int i = 0; i < NV1; i++) cur.V1[i] = NOV;
        printf("word of %zu letters, zone of at most %d tokens, gadgets of at most %d moves, deferring from at most %d rows; least moves to a clean state after each letter:", word.size(), TW, GMAX, DEFER);
        for (size_t s = 0; s < word.size(); s++) { Node nx; step(cur, word[s], nx); auto it = nx.f.find(0); if (it == nx.f.end()) printf(" -"); else printf(" %d", c0 - it->second); cur = nx; }
        printf("  (gadget searches %lld, arrangements %lld)%c", gcalls, gnodes, 10); return 0;
    }
    if (argc < 6) { fprintf(stderr, "usage: profauto7 TW GMAX CR CMAX C0 [maxF] [verbose]%c", 10); return 1; }
    TW = atoi(argv[1]); GMAX = atoi(argv[2]); CR = atoi(argv[3]); CMAX = atoi(argv[4]); C0 = atoi(argv[5]);
    size_t maxF = argc > 6 ? (size_t)atoll(argv[6]) : 2000000; int verbose = argc > 7 ? atoi(argv[7]) : 1;
    printf("profauto7: T=%d zone of at most %d tokens and %d rows, gadget length %d, credit %d for a letter, %d for a move, cap %d, start %d, alphabet %d, deferring from at most %d rows%c", TT, TW, RMAX, GMAX, CR, MC, CMAX, C0, ALPHA, DEFER, 10); fflush(stdout);
    std::vector<Node> nodes; std::unordered_map<std::string, std::vector<int> > byctx;
    auto ctxkey = [&](const std::vector<int> &c, int d, int tag) { std::string s; if (TAGS) s += (char)(65 + tag); for (int i = 0; i < d && i < (int)c.size(); i++) s += (char)(48 + c[i]); return s; };
    auto word_of = [&](int k) { std::vector<int> w; while (nodes[k].parent >= 0) { w.push_back(nodes[k].letter); k = nodes[k].parent; } std::reverse(w.begin(), w.end()); return w; };
    { Node n0; n0.f[0] = C0; for (int i = 0; i < NV; i++) n0.V[i] = NOV; for (int i = 0; i < NV1; i++) n0.V1[i] = NOV; n0.parent = -1; n0.letter = -1; n0.depth = 0; n0.tag = 0; nodes.push_back(n0); byctx[ctxkey(n0.ctx, 0, 0)].push_back(0); }
    if (getenv("PROF_MEET")) { int D = atoi(getenv("PROF_MEET")); double tstart = nowsec();
        std::map<std::string, Node> F; std::vector<std::string> wl; std::set<std::string> inq;
        const int MEETLV = getenv("PROF_MEETLV") ? atoi(getenv("PROF_MEETLV")) : 0;      // > 0: one function for every context AND every level of the best credit (buckets of this width)
        auto keyof = [&](const std::vector<int> &ctx, int tag, int best = 0) { std::string k; k += (char)(48 + (TAGS ? tag : 0)); for (size_t i = 0; i < ctx.size() && (int)i < D; i++) k += (char)(48 + ctx[i]); if (MEETLV > 0) { k += '@'; k += (char)(48 + (best + 40) / MEETLV); } return k; };
        auto trunc = [&](Node &nn) { for (auto it = nn.f.begin(); it != nn.f.end(); ) { int r = (int)((u64)it->first & 15); if (r > D) it = nn.f.erase(it); else ++it; } if ((int)nn.ctx.size() > D) nn.ctx.resize(D); };
        auto meet = [&](Node &x, const Node &y) -> bool { bool ch = false;
            for (auto it = x.f.begin(); it != x.f.end(); ) { auto jt = y.f.find(it->first); if (jt == y.f.end()) { it = x.f.erase(it); ch = true; } else { if (jt->second < it->second) { it->second = jt->second; ch = true; } ++it; } }
            for (int i = 0; i < NV; i++) if (y.V[i] < x.V[i]) { x.V[i] = y.V[i]; ch = true; }
            for (int i = 0; i < NV1; i++) if (y.V1[i] < x.V1[i]) { x.V1[i] = y.V1[i]; ch = true; }
            return ch; };
        auto bestof2 = [&](const Node &nn) { int best = NOV; for (auto &e : nn.f) if (e.second > best) best = e.second; for (int i = 0; i < NV; i++) if (nn.V[i] > best) best = nn.V[i]; for (int i = 0; i < NV1; i++) if (nn.V1[i] > best) best = nn.V1[i]; return best; };
        { Node n0 = nodes[0]; std::string k0 = keyof(n0.ctx, 0, C0); F[k0] = n0; wl.push_back(k0); }
        long long steps = 0, updates = 0; int rounds = 0; std::string deadkey; int deadl = -1;
        while (!wl.empty() && deadkey.empty()) { rounds++; std::vector<std::string> cur; cur.swap(wl); inq.clear();
            std::vector<std::vector<Node> > outs(cur.size()); std::vector<const Node *> srcs(cur.size()); for (size_t i = 0; i < cur.size(); i++) srcs[i] = &F[cur[i]];
            #pragma omp parallel for schedule(dynamic, 1)
            for (long long i = 0; i < (long long)cur.size(); i++) { const Node &c = *srcs[i];
                for (int l = 0; l < NL; l++) { if (!tight(c.ctx.data(), (int)c.ctx.size(), l)) continue; Node nn; step(c, l, nn); nn.tag = (c.tag + LG(l)) % 3; nn.depth = c.depth + 1; nn.letter = l; trunc(nn); outs[i].push_back(nn); } }
            for (size_t i = 0; i < cur.size() && deadkey.empty(); i++) for (Node &nn : outs[i]) { steps++; int nb = bestof2(nn); if (nb == NOV) { deadkey = keyof(nn.ctx, nn.tag, 0) + " (a step gave nothing)"; break; } std::string k2 = keyof(nn.ctx, nn.tag, nb); auto it = F.find(k2); bool ch;
                if (it == F.end()) { F[k2] = nn; ch = true; it = F.find(k2); } else ch = meet(it->second, nn);
                if (ch) { updates++; if (bestof2(it->second) == NOV) { deadkey = k2; deadl = nn.letter; break; } if (!inq.count(k2)) { inq.insert(k2); wl.push_back(k2); } } }
            if (verbose) { int mn = CMAX + 1; size_t st = 0; for (auto &e : F) { int bb = bestof2(e.second); if (bb < mn) mn = bb; st += e.second.f.size(); } printf("  round %d: contexts %zu, to do %zu, steps %lld, updates %lld, least best credit %d, states %zu, %.0f s%c", rounds, F.size(), wl.size(), steps, updates, mn, st, nowsec() - tstart, 10); fflush(stdout); } }
        if (!deadkey.empty()) { printf("MEET: the function of the context %s (tag, then letters, newest first) became empty%cRESULT: the minimum over contexts of %d letters is too weak%c", deadkey.c_str(), 10, D, 10); return 0; }
        int mn = CMAX + 1; for (auto &e : F) { int bb = bestof2(e.second); if (bb < mn) mn = bb; }
        printf("MEET: contexts %zu, steps %lld, updates %lld, rounds %d, least best credit %d%c", F.size(), steps, updates, rounds, mn, 10);
        if (getenv("PROF_DUMP")) { FILE *fo = fopen(getenv("PROF_DUMP"), "w");
            for (auto &en : F) { const Node &o = en.second; fprintf(fo, "%d ", o.tag); if (o.ctx.empty()) fprintf(fo, "-"); for (int x : o.ctx) fprintf(fo, "%d", x); fprintf(fo, " %d", o.depth);
                for (auto &e : o.f) { if (getenv("PROF_DUMPCLEAN") && dirtof(e.first)) continue; int p[12], tr[12]; int r = sunkey(e.first, p, tr); fprintf(fo, " "); if (r == 0) fprintf(fo, "="); for (int i = 0; i < r; i++) { fprintf(fo, "%d", p[i]); if (tr[i] >= 0) fprintf(fo, "%d", tr[i]); else fprintf(fo, "-"); } if (dirtof(e.first)) fprintf(fo, "~%llx", (unsigned long long)dirtof(e.first)); fprintf(fo, ":%d", e.second); }
                for (int x = 0; x < NL; x++) for (int y = 0; y < NL; y++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) if (o.V[vidx(x, y, a, b)] != NOV) fprintf(fo, " V%d%d%d%d:%d", x, y, a, b, (int)o.V[vidx(x, y, a, b)]);
                for (int x = 0; x < NL; x++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) if (o.V1[widx(x, a, b)] != NOV) fprintf(fo, " W%d%d%d:%d", x, a, b, (int)o.V1[widx(x, a, b)]);
                fprintf(fo, "%c", 10); }
            fclose(fo); }
        printf("RESULT: closed. Every word can be read (one function for every context of %d letters)%c", D, 10); return 0; }
    size_t pruned = 0, tested = 0; int minbest = CMAX; long long emptyAt = -1; size_t lastrep = 0, expanded = 0, killed = 0;
    size_t BATCH = getenv("PROF_BATCH") ? (size_t)atoll(getenv("PROF_BATCH")) : 64;
    std::vector<char> dead(1, 0), done(1, 0); compact(nodes[0]); sig_of(nodes[0]);
    std::unordered_map<std::string, std::vector<int> > bypre;
    typedef std::pair<std::pair<int, int>, int> QI; std::priority_queue<QI, std::vector<QI>, std::greater<QI> > pq; pq.push(QI(std::make_pair(C0, 0), 0));
    bool DEADDOM = getenv("PROF_DEADDOM") ? atoi(getenv("PROF_DEADDOM")) != 0 : true;      // removed functions may still prune new ones during the search (the final check does not use them)
    auto leq = [&](const Node &o, const Node &nn) -> bool {
        if (o.nst > nn.nst || o.bestc > nn.bestc || (o.bloom & ~nn.bloom)) return false;      // o needs all its states in nn, with at least its credits
        { size_t j = 0, nj = nn.fv.size(); for (const ST &x : o.fv) { while (j < nj && (nn.fv[j].lo < x.lo || (nn.fv[j].lo == x.lo && nn.fv[j].hi < x.hi))) j++; if (j == nj || nn.fv[j].lo != x.lo || nn.fv[j].hi != x.hi || nn.fv[j].cr < x.cr) return false; } }
        for (int i = 0; i < NV; i++) if (o.V[i] > nn.V[i]) return false;
        for (int i = 0; i < NV1; i++) if (o.V1[i] > nn.V1[i]) return false;
        return true; };
    auto dominated = [&](const Node &nn, int dep, int from) -> bool {
        for (int d = std::min(MINDEP, (int)nn.ctx.size()); d <= dep; d++) { auto it = byctx.find(ctxkey(nn.ctx, d, nn.tag)); if (it == byctx.end()) continue;
            const std::vector<int> &v = it->second; for (size_t k = v.size(); k-- > 0; ) { int id = v[k]; if (id < from) break; if (dead[id] && !DEADDOM) continue; if (leq(nodes[id], nn)) return true; } }
        return false; };
    auto depof = [&](const Node &nn) { int dep = MINDEP; for (auto &x : nn.fv) { int r = (int)(x.lo & 15); if (r > dep) dep = r; } if (dep > (int)nn.ctx.size()) dep = (int)nn.ctx.size(); return dep; };
    auto bestof = [&](const Node &nn) { int best = NOV; for (auto &x : nn.fv) if (x.cr > best) best = x.cr; for (int i = 0; i < NV; i++) if (nn.V[i] > best) best = nn.V[i]; for (int i = 0; i < NV1; i++) if (nn.V1[i] > best) best = nn.V1[i]; return best; };
    const int BACKSUB = getenv("PROF_BACKSUB") ? atoi(getenv("PROF_BACKSUB")) : 1; size_t killedx = 0, skippedsub = 0;
    std::vector<char> prot(nodes.size(), 0);      // protected functions (added by the repair)
    auto isanc = [&](int o, int id) -> bool { int p = nodes[id].parent; int steps = 0; while (p >= 0) { if (p == o) return true; p = nodes[p].parent; if (++steps > 100000) break; } return false; };
    auto deadanc = [&](int id) -> bool { if (id < (int)prot.size() && prot[id]) return false; int p = nodes[id].parent; int steps = 0; while (p >= 0) { if (dead[p]) return true; if (p < (int)prot.size() && prot[p]) return false; p = nodes[p].parent; if (++steps > 100000) break; } return false; };
    int ORDER = getenv("PROF_ORDER") ? atoi(getenv("PROF_ORDER")) : 1;      // 1 = least best credit first, 0 = breadth first
    int vrounds = 0;
  search_again:
    while (!pq.empty()) {
        if (nodes.size() > maxF) { printf("stopped: more than %zu functions%c", maxF, 10); break; }
        if (emptyAt >= 0) break;
        if (GCACHE.size() + PCACHE.size() > TCAP) { std::unordered_map<std::string, std::vector<Edge> >().swap(GCACHE); std::unordered_map<std::string, std::vector<std::pair<std::string, int> > >().swap(PCACHE); tclears++; }
        std::vector<int> batch; while (!pq.empty() && batch.size() < BATCH) { int id = pq.top().second; pq.pop(); if (dead[id] || done[id]) continue; if (BACKSUB && deadanc(id)) { dead[id] = 1; skippedsub++; continue; } done[id] = 1; batch.push_back(id); }
        if (batch.empty()) break;
        std::vector<std::vector<Node> > outv(batch.size()); std::vector<int> empl(batch.size(), -1);
        size_t s_pruned = 0, s_tested = 0; int s_min = 1000;
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:s_pruned,s_tested) reduction(min:s_min)
        for (long long bi = 0; bi < (long long)batch.size(); bi++) { int hh = batch[bi];
            for (int l = 0; l < NL; l++) {
                if (!tight(nodes[hh].ctx.data(), (int)nodes[hh].ctx.size(), l)) continue;
                Node nn; step(nodes[hh], l, nn); compact(nn); sig_of(nn); s_tested++; nn.tag = (nodes[hh].tag + LG(l)) % 3;
                int best = bestof(nn);
                if (best == NOV) { if (empl[bi] < 0) empl[bi] = l; continue; }
                if (best < s_min) s_min = best;
                double td = nowsec(); bool dm = dominated(nn, depof(nn), 0); tadd(3, td);
                if (dm) { s_pruned++; continue; }
                nn.parent = hh; nn.letter = l; nn.depth = nodes[hh].depth + 1;
                outv[bi].push_back(nn);
            }
        }
        expanded += batch.size(); pruned += s_pruned; tested += s_tested; if (s_min < minbest) minbest = s_min;
        for (size_t i = 0; i < batch.size(); i++) if (empl[i] >= 0 && emptyAt < 0) { emptyAt = (long long)batch[i]; std::vector<int> w = word_of(batch[i]); w.push_back(empl[i]); if (getenv("PROF_OUT")) { FILE *fo = fopen(getenv("PROF_OUT"), "w"); for (int x : w) fputc(48 + x, fo); fputc(10, fo); fclose(fo); } printf("EMPTY after the word (%zu letters): %s%c", w.size(), wordstr(w).c_str(), 10); fflush(stdout); }
        int firstnew = (int)nodes.size();
        for (size_t i = 0; i < batch.size(); i++) for (Node &nn : outv[i]) { int dep = depof(nn); if (dominated(nn, dep, firstnew)) { pruned++; continue; }
            int best = bestof(nn); nn.ctx.resize(dep); int id = (int)nodes.size(); nodes.push_back(nn); dead.push_back(0); done.push_back(0);
            std::string key = ctxkey(nodes[id].ctx, dep, nodes[id].tag);
            // pending functions with the same or a longer context that are at least as good are not needed any more
            { auto it = byctx.find(key); if (it != byctx.end()) for (int o : it->second) if (!dead[o] && (BACKSUB || !done[o]) && !(o < (int)prot.size() && prot[o]) && leq(nodes[id], nodes[o]) && !isanc(o, id)) { dead[o] = 1; if (done[o]) killedx++; else killed++; } }
            { auto it = bypre.find(key); if (it != bypre.end()) for (int o : it->second) if (!dead[o] && (BACKSUB || !done[o]) && !(o < (int)prot.size() && prot[o]) && leq(nodes[id], nodes[o]) && !isanc(o, id)) { dead[o] = 1; if (done[o]) killedx++; else killed++; } }
            byctx[key].push_back(id);
            for (int d = std::min(MINDEP, dep); d < dep; d++) bypre[ctxkey(nodes[id].ctx, d, nodes[id].tag)].push_back(id);
            pq.push(QI(std::make_pair(ORDER ? best : nodes[id].depth, ORDER ? nodes[id].depth : id), id)); }
        if (verbose && expanded - lastrep >= 2000) { lastrep = expanded; { size_t alive = 0; for (size_t q = 0; q < nodes.size(); q++) if (!dead[q]) alive++; printf("  expanded %zu, kept %zu (not removed %zu), waiting %zu, dropped while waiting %zu, removed after expansion %zu, skipped below a removed one %zu, pruned %zu, least best credit %d, gadget searches %lld%c", expanded, nodes.size(), alive, pq.size(), killed, killedx, skippedsub, pruned, minbest, gcalls, 10); } fflush(stdout); }
    }
    if (!(getenv("PROF_VERIFY") && atoi(getenv("PROF_VERIFY")) == 0) && pq.empty() && emptyAt < 0 && nodes.size() <= maxF) { long long vtot = 0, vempty = 0; double tv = nowsec(); const bool keepdd = DEADDOM; DEADDOM = false;
        prot.resize(nodes.size(), 0);
        for (size_t f = 0; f < nodes.size(); f++) if (!dead[f] && !prot[f] && nodes[f].parent >= 0 && dead[nodes[f].parent]) dead[f] = 1;      // parents come before their children; a protected function is a root
        std::vector<int> al; for (size_t f = 0; f < nodes.size(); f++) if (!dead[f]) al.push_back((int)f);
        std::vector<std::pair<int, int> > viol;
        #pragma omp parallel for schedule(dynamic, 8) reduction(+:vtot,vempty)
        for (long long i = 0; i < (long long)al.size(); i++) { const Node &c = nodes[al[i]];
            for (int l = 0; l < NL; l++) { if (!tight(c.ctx.data(), (int)c.ctx.size(), l)) continue; Node nn; step(c, l, nn); compact(nn); sig_of(nn); nn.tag = (c.tag + LG(l)) % 3; vtot++;
                if (bestof(nn) == NOV) { vempty++; continue; }
                if (!dominated(nn, depof(nn), 0)) {
                    #pragma omp critical(viol)
                    viol.push_back(std::make_pair(al[i], l)); } } }
        printf("verification %d: %zu functions left (start function left: %s), %lld children, empty %lld, not above a function that is left: %zu, %.0f s%c", ++vrounds, al.size(), dead[0] ? "NO" : "yes", vtot, vempty, viol.size(), nowsec() - tv, 10); fflush(stdout);
        if (vempty > 0 || dead[0]) { printf("verification FAILED%c", 10); emptyAt = 0; }
        else if (!viol.empty() && vrounds < 200) {
            std::sort(viol.begin(), viol.end());
            for (auto &pr : viol) { int hh = pr.first, l = pr.second; Node nn; step(nodes[hh], l, nn); compact(nn); sig_of(nn); nn.tag = (nodes[hh].tag + LG(l)) % 3; int dep = depof(nn);
                if (dominated(nn, dep, 0)) continue;      // one of the functions added a moment ago is below it
                nn.parent = hh; nn.letter = l; nn.depth = nodes[hh].depth + 1; int best = bestof(nn); nn.ctx.resize(dep); int id = (int)nodes.size(); nodes.push_back(nn); dead.push_back(0); done.push_back(0); prot.resize(nodes.size(), 0); prot[id] = 1;
                std::string key = ctxkey(nodes[id].ctx, dep, nodes[id].tag); byctx[key].push_back(id);
                for (int d = std::min(MINDEP, dep); d < dep; d++) bypre[ctxkey(nodes[id].ctx, d, nodes[id].tag)].push_back(id);
                pq.push(QI(std::make_pair(ORDER ? best : nodes[id].depth, ORDER ? nodes[id].depth : id), id)); }
            DEADDOM = keepdd; goto search_again; }
        else if (!viol.empty()) { printf("verification did not settle%c", 10); emptyAt = 0; }
        DEADDOM = keepdd; }
    if (getenv("PROF_UNFOLD") && pq.empty() && emptyAt < 0) { int D = atoi(getenv("PROF_UNFOLD")); double tu = nowsec();
        std::vector<Node> cur; for (size_t f = 0; f < nodes.size(); f++) if (!dead[f]) cur.push_back(nodes[f]);
        printf("unfolding %d letters from %zu functions%c", D, cur.size(), 10); fflush(stdout); bool bad = false;
        for (int lev = 1; lev <= D && !bad; lev++) {
            std::vector<std::vector<Node> > outs(cur.size()); int nbad = 0;
            #pragma omp parallel for schedule(dynamic, 4) reduction(+:nbad)
            for (long long i = 0; i < (long long)cur.size(); i++) { const Node &c = cur[i];
                for (int l = 0; l < NL; l++) { if (!tight(c.ctx.data(), (int)c.ctx.size(), l)) continue; Node nn; step(c, l, nn); compact(nn); sig_of(nn); nn.tag = (c.tag + LG(l)) % 3; nn.depth = c.depth + 1; nn.parent = -1; nn.letter = l;
                    if (bestof(nn) == NOV) { nbad++; continue; }
                    int dep = depof(nn); int want = std::min(lev, (int)nn.ctx.size()); if (dep < want) dep = want; nn.ctx.resize(dep); outs[i].push_back(nn); } }
            if (nbad) { printf("unfolding: %d functions became empty at level %d%c", nbad, lev, 10); bad = true; break; }
            std::vector<Node *> all; for (auto &v : outs) for (Node &nn : v) all.push_back(&nn);
            std::sort(all.begin(), all.end(), [](const Node *x, const Node *y) { if (x->ctx.size() != y->ctx.size()) return x->ctx.size() < y->ctx.size(); if (x->nst != y->nst) return x->nst < y->nst; return x->bestc < y->bestc; });
            std::vector<Node> nxt; std::unordered_map<std::string, std::vector<int> > idx;
            for (Node *pn : all) { Node &nn = *pn; bool red = false; int n = (int)nn.ctx.size();
                for (int d = std::min(lev, n); d <= n && !red; d++) { auto it = idx.find(ctxkey(nn.ctx, d, nn.tag)); if (it == idx.end()) continue; for (int g : it->second) if (leq(nxt[g], nn)) { red = true; break; } }
                if (red) continue; idx[ctxkey(nn.ctx, n, nn.tag)].push_back((int)nxt.size()); nxt.push_back(nn); }
            int mn = 1000; for (auto &nn : nxt) mn = std::min(mn, bestof(nn));
            printf("  level %d: children %zu, minimal %zu, least best credit %d, %.0f s%c", lev, all.size(), nxt.size(), mn, nowsec() - tu, 10); fflush(stdout);
            cur.swap(nxt); }
        if (!bad) { nodes.swap(cur); dead.assign(nodes.size(), 0); done.assign(nodes.size(), 1); } }
    if (getenv("PROF_FLATRESET") && pq.empty() && emptyAt < 0) {      // does a long run of the letter (1;1) reset every kept function?
        int K = atoi(getenv("PROF_FLATRESET")); const int FL = 1;
        std::vector<Node> per; { Node cur = nodes[0]; for (int t = 0; t < K + 6; t++) { Node nx; step(cur, FL, nx); compact(nx); sig_of(nx); cur = nx; if (t >= K) per.push_back(cur); } }
        size_t okc = 0, badc = 0, deadc = 0, total = 0; std::vector<int> badlist;
        #pragma omp parallel for schedule(dynamic, 4) reduction(+:okc,badc,deadc,total)
        for (long long id = 0; id < (long long)nodes.size(); id++) { if (dead[id]) continue; total++;
            Node cur = nodes[id]; bool alive = true;
            for (int t = 0; t < K && alive; t++) { if (!tight(cur.ctx.data(), (int)cur.ctx.size(), FL)) { alive = false; break; } Node nx; step(cur, FL, nx); compact(nx); sig_of(nx); if (bestof(nx) == NOV) { alive = false; break; } cur = nx; }
            if (!alive) { deadc++; continue; }
            bool ok = false; for (size_t j = 0; j < per.size() && !ok; j++) if (leq(per[j], cur)) ok = true;
            if (ok) okc++; else { badc++;
                #pragma omp critical(badlist)
                { if (badlist.size() < 10) badlist.push_back((int)id); } } }
        printf("flat reset after %d letters (1;1): kept functions %zu, at least one of the six periodic functions %zu, not %zu, no tight continuation or dead %zu%c", K, total, okc, badc, deadc, 10);
        for (int id : badlist) { std::vector<int> w = word_of(id); printf("   not reset: word "); for (int x : w) printf("%d", x); printf("%c", 10); }
    }
    printf("expanded %zu, dropped while waiting %zu, still waiting %zu%c", expanded, killed, pq.size(), 10);
    printf("thread-seconds: closure %.0f, rolling %.0f, deferring %.0f, domination %.0f%c", TM[0], TM[1], TM[2], TM[3], 10);
    bool notclosed = !pq.empty() && emptyAt < 0; if (notclosed && nodes.size() <= maxF) { printf("internal: queue not empty%c", 10); }
    printf("functions kept %zu, steps %zu, pruned %zu, least best credit %d, largest depth %d, gadget searches %lld (arrangements %lld)%c", nodes.size(), tested, pruned, minbest, nodes.back().depth, gcalls, gnodes, 10);
    if (emptyAt < 0 && nodes.size() <= maxF && getenv("PROF_DUMP")) { FILE *fo = fopen(getenv("PROF_DUMP"), "w");
        for (size_t f = 0; f < nodes.size(); f++) { if (dead[f]) continue; const Node &o = nodes[f]; fprintf(fo, "%d ", o.tag); if (o.ctx.empty()) fprintf(fo, "-"); for (int x : o.ctx) fprintf(fo, "%d", x); fprintf(fo, " %d", o.depth);
            for (auto &x : o.fv) { std::pair<u128, int> e(withdirt(x.lo, x.hi), x.cr); if (getenv("PROF_DUMPCLEAN") && dirtof(e.first)) continue; int p[12], tr[12]; int r = sunkey(e.first, p, tr); fprintf(fo, " "); if (r == 0) fprintf(fo, "="); for (int i = 0; i < r; i++) { fprintf(fo, "%d", p[i]); if (tr[i] >= 0) fprintf(fo, "%d", tr[i]); else fprintf(fo, "-"); } if (dirtof(e.first)) fprintf(fo, "~%llx", dirtof(e.first)); fprintf(fo, ":%d", e.second); }
            for (int x = 0; x < NL; x++) for (int y = 0; y < NL; y++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) if (o.V[vidx(x, y, a, b)] != NOV) fprintf(fo, " V%d%d%d%d:%d", x, y, a, b, (int)o.V[vidx(x, y, a, b)]);
            for (int x = 0; x < NL; x++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) if (o.V1[widx(x, a, b)] != NOV) fprintf(fo, " W%d%d%d:%d", x, a, b, (int)o.V1[widx(x, a, b)]);
            fprintf(fo, "%c", 10); }
        fclose(fo); }
    if (emptyAt < 0 && nodes.size() <= maxF) printf("RESULT: closed. Every word can be read%c", 10);
    else if (emptyAt >= 0) printf("RESULT: some word cannot be read%c", 10);
    else printf("RESULT: not closed within the limit%c", 10);
    if (getenv("PROF_DEEP")) { int k = atoi(getenv("PROF_DEEP")); size_t st = nodes.size() > (size_t)k * 997 ? nodes.size() - (size_t)k * 997 : 0;
        for (size_t f = st; f < nodes.size(); f += 997) { std::vector<int> w = word_of((int)f); printf("deep %zu depth %d states %zu word ", f, nodes[f].depth, nodes[f].fv.size()); for (int x : w) printf("%d", x); printf("%c", 10); } }
    return 0;
}
