// Monotone-word test.
// A word is MONOTONE in its own affine lift if every move lowers the affine length (by 3 or by 1).
// For x in S_n with exact distance d(x) (from a BFS table) let
//     dmono(x) = least T such that some binary lift w of x has a monotone sorting word of exactly T moves
// (binary lift: every token moves right by e_p or left by n - e_p).  A monotone word of T moves in a lift of
// length l has exactly (3T - l)/2 moves of type -1.  dmono >= d, same parity.
// Reports per (deficit E = X - L, distance d) the distribution of up = (dmono - d)/2, and the largest dmono.
// A node limit is reported separately and is not counted as a failure.
// usage: mono_test N dist.bin stride minD maxnodes [maxUp=3]
//   every element with d >= minD is tested, plus every stride-th element (stride 0: none)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <unordered_set>
#include <omp.h>
typedef unsigned long long u64;
static int N;
static u64 FACT[21];
static inline void unrank(u64 r, int *arr) {
    u64 avail = 0xFEDCBA9876543210ULL;
    for (int i = 0; i < N; i++) {
        u64 f = FACT[N - 1 - i];
        int d = (int)(r / f); r -= (u64)d * f;
        arr[i] = (int)((avail >> (4 * d)) & 15);
        u64 low = (d == 0) ? 0 : ((1ULL << (4 * d)) - 1);
        avail = (avail & low) | ((avail >> 4) & ~low);
    }
}
struct Search {
    int t[16];
    u64 nodes, maxnodes; bool limit;
    std::unordered_set<u64> dead;
    inline int T(int q) const { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } return t[r] + N * k; }
    inline void setT(int q, int v) { int r = q % N, k = q / N; if (r < 0) { r += N; k--; } t[r] = v - N * k; }
    inline u64 key(int ml) const {
        u64 h = 1469598103934665603ULL ^ (u64)ml;
        for (int i = 0; i < N; i++) { h ^= (u64)(t[i] + 64); h *= 1099511628211ULL; h ^= h >> 29; }
        return h;
    }
    bool dfs(int ml, int il) {
        if (ml == 0) { for (int i = 0; i < N; i++) if (t[i] != i) return false; return true; }
        if (++nodes > maxnodes) { limit = true; return false; }
        u64 k = key(ml);
        if (dead.count(k)) return false;
        for (int s = 0; s < N; s++) {
            int v0 = T(s), v1 = T(s + 1), v2 = T(s + 2), v3 = T(s + 3);
            int sm = (v1 < v0) + (v2 < v0) + (v3 < v0);
            if (sm == 3 || (sm == 2 && il > 0)) {
                setT(s, v1); setT(s + 1, v2); setT(s + 2, v3); setT(s + 3, v0);
                bool ok = dfs(ml - 1, il - (sm == 2));
                setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
                if (ok) return true;
                if (limit) return false;
            }
            int lg = (v0 > v3) + (v1 > v3) + (v2 > v3);
            if (lg == 3 || (lg == 2 && il > 0)) {
                setT(s, v3); setT(s + 1, v0); setT(s + 2, v1); setT(s + 3, v2);
                bool ok = dfs(ml - 1, il - (lg == 2));
                setT(s, v0); setT(s + 1, v1); setT(s + 2, v2); setT(s + 3, v3);
                if (ok) return true;
                if (limit) return false;
            }
        }
        dead.insert(k);
        return false;
    }
};
int main(int argc, char **argv) {
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    N = atoi(argv[1]);
    u64 total = FACT[N];
    std::vector<uint8_t> dist(total);
    FILE *f = fopen(argv[2], "rb"); if (!f || fread(dist.data(), 1, total, f) != total) { printf("cannot read table\n"); return 1; } fclose(f);
    long long stride = atoll(argv[3]); int minD = atoi(argv[4]); u64 maxnodes = strtoull(argv[5], 0, 10);
    int maxUp = (argc > 6) ? atoi(argv[6]) : 3;
    int X = (N * N) / 4, D = (X + 4) / 3;
    const int NC = 8;   // columns: 0 tested, 1..5 up = 0..4, 6 none within maxUp, 7 node limit
    static u64 res[80][24][NC];
    static u64 dm[40];
    std::vector<u64> worst;
    #pragma omp parallel
    {
        std::vector<u64> lr(80 * 24 * NC, 0), ldm(40, 0);
        std::vector<u64> lw;
        Search S; S.maxnodes = maxnodes;
        #pragma omp for schedule(dynamic, 256)
        for (long long r = 1; r < (long long)total; r++) {
            int d0 = dist[r];
            bool pick = (d0 >= minD) || (stride > 0 && r % stride == 0);
            if (!pick) continue;
            int arr[16], e[16]; unrank((u64)r, arr);
            int K = 0;
            for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; K++; } e[p] = v; }
            std::vector<std::pair<int, unsigned> > lifts;
            int Lmin = 1 << 30;
            int Tcap = d0 + 2 * maxUp;
            for (unsigned m = 0; m < (1u << N); m++) {
                if (__builtin_popcount(m) != K) continue;
                int t[16];
                for (int p = 0; p < N; p++) t[p] = p + e[p] - (((m >> p) & 1) ? N : 0);
                int l = 0;
                for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
                    int Dd = t[i] - t[j];
                    if (Dd > 0) l += (Dd - 1) / N + 1; else if (Dd < 0) l += (-Dd - 1) / N;
                }
                if (l < Lmin) Lmin = l;
                if (l <= 3 * Tcap) lifts.push_back(std::make_pair(l, m));
            }
            std::sort(lifts.begin(), lifts.end());
            int E = X - Lmin; if (E > 79) E = 79; if (E < 0) E = 0;
            int col = 6; bool anylimit = false; int found = -1;
            for (int up = 0; up <= maxUp && found < 0; up++) {
                int T = d0 + 2 * up;
                for (size_t i = 0; i < lifts.size(); i++) {
                    int l = lifts[i].first; unsigned m = lifts[i].second;
                    if (l > 3 * T) break;
                    if ((3 * T - l) & 1) continue;
                    int il = (3 * T - l) / 2;
                    if (il > T) continue;
                    for (int p = 0; p < N; p++) S.t[p] = p + e[p] - (((m >> p) & 1) ? N : 0);
                    S.nodes = 0; S.limit = false; S.dead.clear();
                    bool ok = S.dfs(T, il);
                    if (ok) { found = up; break; }
                    if (S.limit) anylimit = true;
                }
            }
            if (found >= 0) col = 1 + (found > 4 ? 4 : found);
            else if (anylimit) col = 7;
            lr[(E * 24 + d0) * NC + 0]++; lr[(E * 24 + d0) * NC + col]++;
            if (found >= 0) { int v = d0 + 2 * found; ldm[v]++; if (v > D && lw.size() < 500) lw.push_back((u64)r); }
            else if (lw.size() < 500) lw.push_back((u64)r);
        }
        #pragma omp critical
        {
            for (int a = 0; a < 80; a++) for (int b = 0; b < 24; b++) for (int c = 0; c < NC; c++) res[a][b][c] += lr[(a * 24 + b) * NC + c];
            for (int i = 0; i < 40; i++) dm[i] += ldm[i];
            worst.insert(worst.end(), lw.begin(), lw.end());
        }
    }
    printf("N=%d X=%d D=%d stride=%lld minD=%d maxnodes=%llu maxUp=%d\n", N, X, D, stride, minD, maxnodes, maxUp);
    printf("  E   d    tested      up=0      up=1      up=2      up=3     up>=4   none  nodelimit\n");
    u64 tot[NC]; for (int c = 0; c < NC; c++) tot[c] = 0;
    for (int a = 0; a < 80; a++) for (int b = 0; b < 24; b++) if (res[a][b][0]) {
        if (res[a][b][0] != res[a][b][1])
            printf("%3d %3d %9llu %9llu %9llu %9llu %9llu %9llu %6llu %8llu\n", a, b, res[a][b][0], res[a][b][1], res[a][b][2], res[a][b][3], res[a][b][4], res[a][b][5], res[a][b][6], res[a][b][7]);
        for (int c = 0; c < NC; c++) tot[c] += res[a][b][c];
    }
    printf("(rows with up=0 for every element are not printed)\n");
    printf("TOTAL tested=%llu up0=%llu up1=%llu up2=%llu up3=%llu up4+=%llu none=%llu nodelimit=%llu\n", tot[0], tot[1], tot[2], tot[3], tot[4], tot[5], tot[6], tot[7]);
    printf("dmono histogram:");
    for (int i = 0; i < 40; i++) if (dm[i]) printf(" %d:%llu", i, dm[i]);
    printf("\n");
    std::sort(worst.begin(), worst.end());
    printf("elements with dmono > D or undecided: %llu (first ranks:", (u64)worst.size());
    for (size_t i = 0; i < worst.size() && i < 12; i++) printf(" %llu", worst[i]);
    printf(")\n");
    return 0;
}
