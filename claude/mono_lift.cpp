// Monotone-word search for one permutation and explicitly given binary lifts (up to 64 tokens).
// usage: mono_lift N T "p0,p1,..." maxnodes "mask1,mask2,..." [nf]
//   mask = hexadecimal bit mask of the left-movers (bit p = token at position p moves left).
// For each lift (in the given order) with affine length l <= 3T and l = 3T mod 2: depth-first search over words of
// exactly T moves in which every move lowers the affine length by 3 or by 1 (exactly (3T - l)/2 moves of type -1).
// Output as mono_one: FOUND / EXHAUSTED / LIMIT, the left-movers and the word (sL = token at s jumps right,
// sR = token at s+3 jumps left; a star marks a move of type -1).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <unordered_set>
typedef unsigned long long u64;
static int N;
struct Search {
    int t[64];
    u64 nodes, maxnodes; bool limit; int nf = 0;
    std::unordered_set<u64> dead;
    std::vector<int> word;
    inline int T(int q) const { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } return t[r] + N * k; }
    inline void setT(int q, int v) { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } t[r] = v - N * k; }
    inline u64 key(int ml) const {
        u64 h = 1469598103934665603ULL ^ (u64)ml;
        for (int i = 0; i < N; i++) { h ^= (u64)(t[i] + 512); h *= 1099511628211ULL; h ^= h >> 29; }
        return h;
    }
    bool dfs(int ml, int il, int started = 0) {
        if (ml == 0) { for (int i = 0; i < N; i++) if (t[i] != i) return false; return true; }
        if (++nodes > maxnodes) { limit = true; return false; }
        u64 k = key(ml) ^ (started ? 0x9E3779B97F4A7C15ULL : 0ULL) ^ ((u64)il * 0xD1B54A32D192ED03ULL);
        if (dead.count(k)) return false;
        for (int pass = 0; pass < 2; pass++) {
            // pass 0: moves that lower the length by 3, pass 1: moves of type -1
            for (int s = 0; s < N; s++) {
                int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
                int sm = (v1 < v0) + (v2 < v0) + (v3 < v0);
                bool okJ = (pass == 0) ? (sm == 3) : (sm == 2 && il > 0);
                if (nf == 2 && (started || sm == 2)) okJ = false;
                if (okJ) {
                    setT(s, v1); setT(s + 1, v2); setT(s + 2, v3); setT(s + 3, v0);
                    word.push_back(2 * s + 0 + 1000 * (sm == 2));
                    bool ok = dfs(ml - 1, il - (sm == 2), started | ((nf == 1 && sm == 2) ? 1 : 0));
                    setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
                    if (ok) return true;
                    word.pop_back();
                    if (limit) return false;
                }
                int lg = (v0 > v3) + (v1 > v3) + (v2 > v3);
                bool okK = (pass == 0) ? (lg == 3) : (lg == 2 && il > 0);
                if (nf == 1 && (started || lg == 2)) okK = false;
                if (okK) {
                    setT(s, v3); setT(s + 1, v0); setT(s + 2, v1); setT(s + 3, v2);
                    word.push_back(2 * s + 1 + 1000 * (lg == 2));
                    bool ok = dfs(ml - 1, il - (lg == 2), started | ((nf == 2 && lg == 2) ? 1 : 0));
                    setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
                    if (ok) return true;
                    word.pop_back();
                    if (limit) return false;
                }
            }
        }
        dead.insert(k);
        return false;
    }
};
int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: mono_lift N T perm maxnodes masks [nf]\n"); return 1; }
    N = atoi(argv[1]); int T = atoi(argv[2]);
    std::string ps = argv[3];
    for (size_t i = 0; i < ps.size(); i++) if (ps[i] == (char)44) ps[i] = (char)32;
    int arr[64]; { char *q = &ps[0]; for (int i = 0; i < N; i++) arr[i] = (int)strtol(q, &q, 10); }
    u64 maxnodes = strtoull(argv[4], 0, 10);
    std::string ms = argv[5];
    for (size_t i = 0; i < ms.size(); i++) if (ms[i] == (char)44) ms[i] = (char)32;
    std::vector<u64> masks; { char *q = &ms[0]; while (*q) { char *e; u64 v = strtoull(q, &e, 16); if (e == q) break; masks.push_back(v); q = e; } }
    int e[64], K = 0;
    for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; K++; } e[p] = v; }
    Search S; S.maxnodes = maxnodes; S.nf = (argc > 6) ? atoi(argv[6]) : 0;
    bool anylimit = false; long long tried = 0;
    for (size_t i = 0; i < masks.size(); i++) {
        u64 m = masks[i];
        if (__builtin_popcountll(m) != K) continue;
        int t[64];
        for (int p = 0; p < N; p++) t[p] = p + e[p] - (((m >> p) & 1ULL) ? N : 0);
        int l = 0;
        for (int a = 0; a < N; a++) for (int b = a + 1; b < N; b++) {
            int Dd = t[a] - t[b];
            if (Dd > 0) l += (Dd - 1) / N + 1; else if (Dd < 0) l += (-Dd - 1) / N;
        }
        if (l > 3 * T || ((3 * T - l) & 1)) continue;
        int il = (3 * T - l) / 2;
        if (il > T) continue;
        tried++;
        for (int p = 0; p < N; p++) S.t[p] = t[p];
        S.nodes = 0; S.limit = false; S.dead.clear(); S.word.clear();
        bool ok = S.dfs(T, il);
        if (ok) {
            printf("FOUND monotone word, %d moves, lift length %d, moves of type -1: %d, lifts tried %lld\n  left movers:", T, l, il, tried);
            for (int p = 0; p < N; p++) if ((m >> p) & 1ULL) printf(" %d", p);
            printf("\n  word:");
            for (size_t j = 0; j < S.word.size(); j++) { int w = S.word[j]; int imp = w / 1000; w %= 1000; printf(" %d%s%s", w / 2, (w & 1) ? "R" : "L", imp ? "*" : ""); }
            printf("\n");
            return 0;
        }
        if (S.limit) anylimit = true;
    }
    printf("%s after %lld lifts\n", anylimit ? "LIMIT (undecided)" : "EXHAUSTED: no monotone word of this length in the given lifts", tried);
    return 0;
}
