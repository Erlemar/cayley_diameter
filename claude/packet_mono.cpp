// Test of rigid-triple insertion against exact distances.
// For every x in S_n with a rigid triple T (cyclically consecutive positions p,p+1,p+2 holding
// cyclically consecutive tokens v,v+1,v+2), take the minimal lift (both tie options for T if
// available), delete T to get the degree-zero child lift w' and its physical permutation x' in
// S_{n-3}.  c(T) = number of tokens crossing T in the lift = (l(w) - l(w'))/3.
// Records the distribution of  ins = d(x) - d(x') - c(T)   (insertion lemma would give ins <= 0)
// and of dW = W(x) - W(x') with W = 3d - L (true minimal lengths).
// Usage: packet_mono N distN.bin distN-3.bin
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>
typedef unsigned long long u64;
static u64 FACT[21];
static inline void unrank(int N, u64 r, int *arr) {
    u64 avail = 0xFEDCBA9876543210ULL;
    for (int i = 0; i < N; i++) {
        u64 f = FACT[N - 1 - i];
        int d = (int)(r / f); r -= (u64)d * f;
        arr[i] = (int)((avail >> (4 * d)) & 15);
        u64 low = (d == 0) ? 0 : ((1ULL << (4 * d)) - 1);
        avail = (avail & low) | ((avail >> 4) & ~low);
    }
}
static inline u64 rankp(int N, const int *arr) {
    u64 r = 0; unsigned used = 0;
    for (int i = 0; i < N; i++) {
        int v = arr[i];
        int c = v - __builtin_popcount(used & ((1u << v) - 1));
        r += (u64)c * FACT[N - 1 - i];
        used |= 1u << v;
    }
    return r;
}
static inline int floordiv(int a, int b) { int q = a / b; if ((a % b != 0) && ((a < 0) != (b < 0))) q--; return q; }
// crossing length of a lift given displacements d (positions 0..N-1), any spread
static inline int lift_len(int N, const int *d) {
    int L = 0;
    for (int i = 0; i < N; i++) { int ti = i + d[i]; for (int j = i + 1; j < N; j++) {
        int tj = j + d[j];
        // number of k with (i - (j+kN)) * (ti - (tj+kN)) < 0
        for (int k = -3; k <= 3; k++) { long long a = i - (j + k * N), b = ti - (tj + k * N); if (a * b < 0) L++; }
    } }
    return L;
}
// minimal lift displacements with tie info; returns k, cutoff value bval (e of the boundary), and
// fills e[], d[] with ties resolved so that tokens in mask "preferL" go left first among ties.
static inline int Lmin(int N, const int *arr) {
    int e[16], d[16], idx[16]; int k = 0;
    for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; k++; } e[p] = v; idx[p] = p; }
    std::sort(idx, idx + N, [&](int x, int y) { return e[x] > e[y]; });
    for (int t = 0; t < N; t++) d[idx[t]] = (t < k) ? e[idx[t]] - N : e[idx[t]];
    return lift_len(N, d);
}
#define HR 60
int main(int argc, char **argv) {
    int N = atoi(argv[1]); int M = N - 3;
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    u64 total = FACT[N], totalM = FACT[M];
    std::vector<uint8_t> dn(total), dm(totalM);
    FILE *f = fopen(argv[2], "rb"); if (fread(dn.data(), 1, total, f) != total) return 1; fclose(f);
    f = fopen(argv[3], "rb"); if (fread(dm.data(), 1, totalM, f) != totalM) return 1; fclose(f);
    static u64 hins[2 * HR + 1], hdw[2 * HR + 1], hbest[2 * HR + 1];
    u64 npairs = 0, nx = 0, lenbad = 0;
    long long worst = -1000; u64 worst_r = 0; int worst_p = 0, worst_side = 0;
    #pragma omp parallel
    {
        u64 lins[2 * HR + 1], ldw[2 * HR + 1], lbest[2 * HR + 1];
        memset(lins, 0, sizeof(lins)); memset(ldw, 0, sizeof(ldw)); memset(lbest, 0, sizeof(lbest));
        u64 lpairs = 0, lnx = 0, llenbad = 0;
        long long lworst = -1000; u64 lworst_r = 0; int lworst_p = 0, lworst_side = 0;
        #pragma omp for schedule(dynamic, 65536)
        for (long long r = 0; r < (long long)total; r++) {
            int arr0[16];
            unrank(N, (u64)r, arr0);
            int best_ins = 1000; int Lx = -1;
            for (int p = 0; p < N; p++) {
                int v = arr0[p];
                if (arr0[(p + 1) % N] != (v + 1) % N || arr0[(p + 2) % N] != (v + 2) % N) continue;
                // conjugate so the triple sits at positions 0,1,2
                int arr[16];
                for (int q = 0; q < N; q++) arr[q] = ((arr0[(q + p) % N] - p) % N + N) % N;
                int e[16], d[16], idx[16]; int k = 0;
                for (int q = 0; q < N; q++) { int vv = arr[q] - q; if (vv < 0) { vv += N; k++; } e[q] = vv; idx[q] = q; }
                // two tie-break orders: triple tokens first (prefer left) or last (prefer right)
                for (int side = 0; side < 2; side++) {
                    std::sort(idx, idx + N, [&](int x, int y) {
                        if (e[x] != e[y]) return e[x] > e[y];
                        int tx = (x < 3), ty = (y < 3);
                        if (tx != ty) return side == 0 ? (tx > ty) : (tx < ty);
                        return x < y; });
                    for (int t = 0; t < N; t++) d[idx[t]] = (t < k) ? e[idx[t]] - N : e[idx[t]];
                    if (!(d[0] == d[1] && d[1] == d[2])) continue;       // triple split by ties
                    if (side == 1) {
                        // skip if identical to side 0 result (no tie involving the triple)
                        int e0 = e[0]; int cnt_gt = 0, cnt_eq = 0;
                        for (int q = 0; q < N; q++) { cnt_gt += (e[q] > e0); cnt_eq += (e[q] == e0); }
                        bool tie_boundary = (cnt_gt < k) && (k < cnt_gt + cnt_eq);
                        if (!tie_boundary) continue;
                    }
                    int lw = lift_len(N, d);
                    if (Lx < 0) Lx = lw;
                    int tau = d[0];                                        // lifted target of token at position 0
                    int cd[16];                                            // child displacements
                    int cc[16];
                    for (int q = 3; q < N; q++) {
                        int t = q + d[q];
                        int C = floordiv(t - tau - 1, N) + 1;              // number of T copies (k>=0) below t, signed
                        int tc = t - 3 * C;
                        int qc = q - 3;
                        cd[qc] = tc - qc;
                        cc[qc] = ((tc % M) + M) % M;
                    }
                    int lwc = lift_len(M, cd);
                    int deg = 0; for (int q = 0; q < M; q++) deg += cd[q];
                    if (deg != 0 || (lw - lwc) % 3 != 0 || lw - lwc < 0) { llenbad++; continue; }
                    int cT = (lw - lwc) / 3;
                    int Lc = Lmin(M, cc);
                    int dx = dn[r], dc = dm[rankp(M, cc)];
                    int ins = dx - dc - cT;
                    int dW = (3 * dx - lw) - (3 * dc - Lc);
                    lpairs++;
                    if (ins >= -HR && ins <= HR) lins[ins + HR]++;
                    if (dW >= -HR && dW <= HR) ldw[dW + HR]++;
                    if (ins < best_ins) best_ins = ins;
                    if (ins > lworst) { lworst = ins; lworst_r = r; lworst_p = p; lworst_side = side; }
                }
            }
            if (best_ins < 1000) { lnx++; if (best_ins >= -HR && best_ins <= HR) lbest[best_ins + HR]++; }
        }
        #pragma omp critical
        {
            for (int i = 0; i <= 2 * HR; i++) { hins[i] += lins[i]; hdw[i] += ldw[i]; hbest[i] += lbest[i]; }
            npairs += lpairs; nx += lnx; lenbad += llenbad;
            if (lworst > worst) { worst = lworst; worst_r = lworst_r; worst_p = lworst_p; worst_side = lworst_side; }
        }
    }
    printf("N=%d (x,T,type) triples=%llu  distinct x with a rigid triple=%llu  rejected(len/deg)=%llu\n", N, npairs, nx, lenbad);
    printf("distribution of ins = d(x) - d(x') - c(T):\n");
    for (int i = 0; i <= 2 * HR; i++) if (hins[i]) printf("   %d : %llu\n", i - HR, hins[i]);
    printf("distribution over x of min_T ins:\n");
    for (int i = 0; i <= 2 * HR; i++) if (hbest[i]) printf("   %d : %llu\n", i - HR, hbest[i]);
    printf("distribution of dW = W(x) - W(x'):\n");
    for (int i = 0; i <= 2 * HR; i++) if (hdw[i]) printf("   %d : %llu\n", i - HR, hdw[i]);
    int arr[16]; unrank(N, worst_r, arr);
    printf("worst ins=%lld at p=%d side=%d x=[", worst, worst_p, worst_side);
    for (int i = 0; i < N; i++) printf("%d%s", arr[i], i + 1 < N ? "," : "");
    printf("]\n");
    return 0;
}
