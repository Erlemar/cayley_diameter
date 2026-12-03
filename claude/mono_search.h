// Monotone-word search in lift space (shared by band_mono.cpp).
// test(arr, T, maxnodes): is there a binary lift of the permutation arr and a word of exactly T moves in which
// every move lowers the affine length by 3 or by 1?   returns 1 found, 0 exhausted, -1 node limit.
// On success *excess = (l - L)/2 for the lift used and *m1 = number of moves of type -1.
#pragma once
#include <cstdint>
#include <vector>
#include <algorithm>
#include <unordered_set>
struct MonoSearch {
    typedef unsigned long long u64m;
    int n;
    int t[32];
    u64m nodes, maxnodes; bool limit; int allowJ = 1, allowK = 1; int nf = 0;
    std::unordered_set<u64m> dead;
    std::vector<int> word; bool rec = false;
    inline int T(int q) const { int r = q % n, k = q / n; if (r < 0) { r += n; k--; } return t[r] + n * k; }
    inline void setT(int q, int v) { int r = q % n, k = q / n; if (r < 0) { r += n; k--; } t[r] = v - n * k; }
    inline u64m key(int ml) const {
        u64m h = 1469598103934665603ULL ^ (u64m)ml;
        for (int i = 0; i < n; i++) { h ^= (u64m)(t[i] + 128); h *= 1099511628211ULL; h ^= h >> 29; }
        return h;
    }
    bool dfs(int ml, int il, int started = 0) {
        if (ml == 0) { for (int i = 0; i < n; i++) if (t[i] != i) return false; return true; }
        if (++nodes > maxnodes) { limit = true; return false; }
        u64m k = key(ml) ^ (started ? 0x9E3779B97F4A7C15ULL : 0ULL);
        if (dead.count(k)) return false;
        for (int s = 0; s < n; s++) {
            int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
            int sm = (v1 < v0) + (v2 < v0) + (v3 < v0);
            bool okJ = allowJ && (sm == 3 || (sm == 2 && il > 0));
            if (nf == 2 && (started || sm == 2)) okJ = okJ && false;
            if (nf == 2 && !started && sm == 3) okJ = allowJ;
            if (okJ) {
                setT(s, v1); setT(s + 1, v2); setT(s + 2, v3); setT(s + 3, v0);
                if (rec) word.push_back(2 * s + 100 * (sm == 2));
                bool ok = dfs(ml - 1, il - (sm == 2), started | ((nf == 1 && sm == 2) ? 1 : 0));
                if (rec && !ok) word.pop_back();
                setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
                if (ok) return true;
                if (limit) return false;
            }
            int lg = (v0 > v3) + (v1 > v3) + (v2 > v3);
            bool okK = allowK && (lg == 3 || (lg == 2 && il > 0));
            if (nf == 1 && (started || lg == 2)) okK = false;
            if (okK) {
                setT(s, v3); setT(s + 1, v0); setT(s + 2, v1); setT(s + 3, v2);
                if (rec) word.push_back(2 * s + 1 + 100 * (lg == 2));
                bool ok = dfs(ml - 1, il - (lg == 2), started | ((nf == 2 && lg == 2) ? 1 : 0));
                if (rec && !ok) word.pop_back();
                setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
                if (ok) return true;
                if (limit) return false;
            }
        }
        dead.insert(k);
        return false;
    }
    // ---- unit count over perfect-reachable states -------------------------------------------------
    // units(mode): mode 0 = sum over tokens of (-code mod 3), mode 1 = same for dual codes
    int unitsJ() const {
        int U = 0;
        for (int p = 0; p < n; p++) { int c = 0; int tp = t[p];
            for (int q = p + 1; q < p + 3 * n; q++) if (T(q) < tp) c++;
            U += (3 - c % 3) % 3; }
        return U;
    }
    int unitsK() const {
        int U = 0;
        for (int p = 0; p < n; p++) { int c = 0; int tp = t[p];
            for (int q = p - 1; q > p - 3 * n; q--) if (T(q) > tp) c++;
            U += (3 - c % 3) % 3; }
        return U;
    }
    int rawMode = 0;
    int imin(int U) const { return rawMode ? U : ((U & 1) ? U + 3 : U); }
    int bestU; std::unordered_set<u64m> seenP; u64m pnodes, pmax;
    void explore() {
        if (++pnodes > pmax) return;
        u64m k = key(0);
        if (!seenP.insert(k).second) return;
        int u = std::min(imin(unitsJ()), imin(unitsK()));
        if (u < bestU) bestU = u;
        if (bestU == 0) return;
        for (int s = 0; s < n; s++) {
            int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
            if (v1 < v0 && v2 < v0 && v3 < v0) {
                setT(s, v1); setT(s + 1, v2); setT(s + 2, v3); setT(s + 3, v0);
                explore();
                setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
            }
            if (v0 > v3 && v1 > v3 && v2 > v3) {
                setT(s, v3); setT(s + 1, v0); setT(s + 2, v1); setT(s + 3, v2);
                explore();
                setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
            }
        }
    }
    // least value of  2*excess + imin(units)  over binary lifts of excess <= maxExcess and perfect-reachable states
    int ustar(const int *arr, int nn, int maxExcess, u64m maxn, bool *hitLimit) {
        n = nn; pmax = maxn;
        int e[32], K = 0;
        for (int p = 0; p < n; p++) { int v = arr[p] - p; if (v < 0) { v += n; K++; } e[p] = v; }
        std::vector<std::pair<int, unsigned> > lifts;
        int Lmin = 1 << 30;
        unsigned top = 1u << n;
        for (unsigned m = 0; m < top; m++) {
            if (__builtin_popcount(m) != K) continue;
            int tt[32];
            for (int p = 0; p < n; p++) tt[p] = p + e[p] - (((m >> p) & 1) ? n : 0);
            int l = 0;
            for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
                int Dd = tt[i] - tt[j];
                if (Dd > 0) l += (Dd - 1) / n + 1; else if (Dd < 0) l += (-Dd - 1) / n;
            }
            if (l < Lmin) Lmin = l;
            lifts.push_back(std::make_pair(l, m));
        }
        std::sort(lifts.begin(), lifts.end());
        int best = 1 << 30; *hitLimit = false;
        for (size_t i = 0; i < lifts.size(); i++) {
            int l = lifts[i].first; unsigned m = lifts[i].second;
            int ex = (l - Lmin) / 2; if (ex > maxExcess) break;
            if (2 * ex >= best) break;
            for (int p = 0; p < n; p++) t[p] = p + e[p] - (((m >> p) & 1) ? n : 0);
            bestU = 1 << 30; seenP.clear(); pnodes = 0;
            explore();
            if (pnodes > pmax) *hitLimit = true;
            if (2 * ex + bestU < best) best = 2 * ex + bestU;
        }
        return best;
    }
    int test(const int *arr, int nn, int Tm, u64m mx, int maxExcess, int *excess, int *m1) {
        n = nn; maxnodes = mx;
        int e[32], K = 0;
        for (int p = 0; p < n; p++) { int v = arr[p] - p; if (v < 0) { v += n; K++; } e[p] = v; }
        std::vector<std::pair<int, unsigned> > lifts;
        int Lmin = 1 << 30;
        unsigned top = 1u << n;
        for (unsigned m = 0; m < top; m++) {
            if (__builtin_popcount(m) != K) continue;
            int tt[32];
            for (int p = 0; p < n; p++) tt[p] = p + e[p] - (((m >> p) & 1) ? n : 0);
            int l = 0;
            for (int i = 0; i < n && l <= 3 * Tm; i++) for (int j = i + 1; j < n; j++) {
                int Dd = tt[i] - tt[j];
                if (Dd > 0) l += (Dd - 1) / n + 1; else if (Dd < 0) l += (-Dd - 1) / n;
            }
            if (l < Lmin) Lmin = l;
            if (l <= 3 * Tm) lifts.push_back(std::make_pair(l, m));
        }
        std::sort(lifts.begin(), lifts.end());
        bool anylimit = false;
        for (size_t i = 0; i < lifts.size(); i++) {
            int l = lifts[i].first; unsigned m = lifts[i].second;
            if ((l - Lmin) / 2 > maxExcess) break;
            if ((3 * Tm - l) & 1) continue;
            int il = (3 * Tm - l) / 2;
            if (il > Tm) continue;
            for (int p = 0; p < n; p++) t[p] = p + e[p] - (((m >> p) & 1) ? n : 0);
            nodes = 0; limit = false; dead.clear();
            if (dfs(Tm, il)) { *excess = (l - Lmin) / 2; *m1 = il; return 1; }
            if (limit) anylimit = true;
        }
        return anylimit ? -1 : 0;
    }
};
