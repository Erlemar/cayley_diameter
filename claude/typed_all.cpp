// Cost of every minimal binary lift (typing) of one permutation.
// For each minimal lift: least T in {f, f+2, ..., f+extra} with a monotone word of exactly T moves from THAT lift.
// Output per lift: word over R<delta>/L<s> (code notation), W = 3T - L, or LIMIT / none.
// usage: typed_all N "p0,p1,..." maxnodes [extra=6] [threads]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <algorithm>
#include <omp.h>
#include "mono_search.h"
int main(int argc, char **argv) {
    int N = atoi(argv[1]);
    std::string ps = argv[2];
    for (size_t i = 0; i < ps.size(); i++) if (ps[i] == (char)44) ps[i] = (char)32;
    int arr[32]; { char *q = &ps[0]; for (int i = 0; i < N; i++) arr[i] = (int)strtol(q, &q, 10); }
    unsigned long long maxnodes = strtoull(argv[3], 0, 10);
    int extra = (argc > 4) ? atoi(argv[4]) : 6;
    if (argc > 5) omp_set_num_threads(atoi(argv[5]));
    int e[32], K = 0;
    for (int p = 0; p < N; p++) { int v = arr[p] - p; if (v < 0) { v += N; K++; } e[p] = v; }
    std::vector<std::pair<int, unsigned> > lifts; int Lmin = 1 << 30;
    for (unsigned m = 0; m < (1u << N); m++) {
        if (__builtin_popcount(m) != K) continue;
        int t[32];
        for (int p = 0; p < N; p++) t[p] = p + e[p] - (((m >> p) & 1) ? N : 0);
        int l = 0;
        for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
            int Dd = t[i] - t[j];
            if (Dd > 0) l += (Dd - 1) / N + 1; else if (Dd < 0) l += (-Dd - 1) / N;
        }
        if (l < Lmin) { Lmin = l; lifts.clear(); }
        if (l == Lmin) lifts.push_back(std::make_pair(l, m));
    }
    int L = Lmin, fl = (L + 2 * (L % 3)) / 3;
    if (getenv("TYPING")) {
        // only the lift whose left movers are the L positions of the given word; print the word found
        std::string ty = getenv("TYPING"); unsigned m = 0;
        for (int p = 0; p < N; p++) if (ty[p] == 'L') m |= 1u << p;
        MonoSearch MS; MS.rec = true;
        for (int T = fl; T <= fl + extra; T += 2) {
            MS.n = N; MS.maxnodes = maxnodes;
            for (int p = 0; p < N; p++) MS.t[p] = p + e[p] - (((m >> p) & 1) ? N : 0);
            int l = 0;
            for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) { int Dd = MS.t[i] - MS.t[j]; if (Dd > 0) l += (Dd - 1) / N + 1; else if (Dd < 0) l += (-Dd - 1) / N; }
            if ((3 * T - l) & 1) continue;
            MS.nodes = 0; MS.limit = false; MS.dead.clear(); MS.word.clear();
            if (MS.dfs(T, (3 * T - l) / 2)) {
                printf("typing %s: lift length %d, T=%d, W(lift)=%d\n  word:", ty.c_str(), l, T, 3 * T - l);
                for (size_t j = 0; j < MS.word.size(); j++) { int w = MS.word[j]; int imp = w / 100; w %= 100; printf(" %d%s%s", w / 2, (w & 1) ? "R" : "L", imp ? "*" : ""); }
                printf("\n"); return 0;
            }
            if (MS.limit) { printf("LIMIT at T=%d\n", T); return 0; }
        }
        printf("none\n"); return 0;
    }
    std::vector<int> res(lifts.size(), -1), lim(lifts.size(), 0);
    #pragma omp parallel
    {
        MonoSearch MS;
        #pragma omp for schedule(dynamic, 1)
        for (long long idx = 0; idx < (long long)lifts.size(); idx++) {
            unsigned m = lifts[idx].second;
            for (int T = fl; T <= fl + extra; T += 2) {
                MS.n = N; MS.maxnodes = maxnodes;
                for (int p = 0; p < N; p++) MS.t[p] = p + e[p] - (((m >> p) & 1) ? N : 0);
                MS.nodes = 0; MS.limit = false; MS.dead.clear();
                if (MS.dfs(T, (3 * T - L) / 2)) { res[idx] = T; break; }
                if (MS.limit) { lim[idx] = T; break; }
            }
        }
    }
    std::map<int, int> hist;
    for (size_t i = 0; i < lifts.size(); i++) {
        unsigned m = lifts[i].second; int t[32];
        for (int p = 0; p < N; p++) t[p] = p + e[p] - (((m >> p) & 1) ? N : 0);
        std::string w;
        for (int p = 0; p < N; p++) {
            int c = 0;
            for (int q = p + 1; q < p + 3 * N; q++) { int r = q % N, k = q / N; if (t[r] + N * k < t[p]) c++; }
            char buf[16];
            if ((m >> p) & 1) snprintf(buf, sizeof buf, "L%d ", c); else snprintf(buf, sizeof buf, "R%d ", K - c);
            w += buf;
        }
        if (res[i] >= 0) { hist[3 * res[i] - L]++; printf("%sW=%d\n", w.c_str(), 3 * res[i] - L); }
        else if (lim[i]) { hist[-1]++; printf("%sLIMIT T=%d\n", w.c_str(), lim[i]); }
        else { hist[-2]++; printf("%snone\n", w.c_str()); }
    }
    printf("N=%d K=%d L=%d f=%d minimal lifts=%zu  W histogram (-1 limit, -2 none):", N, K, L, fl, lifts.size());
    for (auto &kv : hist) printf(" %d:%d", kv.first, kv.second);
    printf("\n");
    return 0;
}
