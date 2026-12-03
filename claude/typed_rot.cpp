// Sorting cost of a prescribed lift.
// Mode A (default): the rotation rho_b with every typing (set of b left movers), up to cyclic rotation of the word.
// For each typing: least T (from f(l), step 2, up to Tmax) with a monotone word of exactly T moves from THAT lift.
// Output: one line per necklace: typing word, T, W = 3T - l, number of perfect moves available initially.
// usage: typed_rot N b maxnodes [Tmaxextra=8]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <omp.h>
#include "mono_search.h"
int main(int argc, char **argv) {
    int N = atoi(argv[1]), b = atoi(argv[2]); unsigned long long maxnodes = strtoull(argv[3], 0, 10);
    int extra = (argc > 4) ? atoi(argv[4]) : 8;
    int a = N - b; int l = a * b; int fl = (l + 2 * (l % 3)) / 3;
    std::vector<unsigned> reps;
    for (unsigned m = 0; m < (1u << N); m++) {
        if (__builtin_popcount(m) != b) continue;
        unsigned best = m, r = m;
        // canonical under rotation and reflection-with-type-swap is not a symmetry in general; use rotation only
        for (int k = 1; k < N; k++) { r = ((r >> 1) | ((r & 1u) << (N - 1))); if (r < best) best = r; }
        if (best == m) reps.push_back(m);
    }
    std::vector<int> resT(reps.size(), -1), resLim(reps.size(), 0);
    #pragma omp parallel
    {
        MonoSearch MS;
        #pragma omp for schedule(dynamic, 1)
        for (long long idx = 0; idx < (long long)reps.size(); idx++) {
            unsigned m = reps[idx];
            for (int T = fl; T <= fl + extra; T += 2) {
                MS.n = N; MS.maxnodes = maxnodes;
                for (int p = 0; p < N; p++) MS.t[p] = ((m >> p) & 1) ? p - a : p + b;
                int il = (3 * T - l) / 2;
                MS.nodes = 0; MS.limit = false; MS.dead.clear();
                if (MS.dfs(T, il)) { resT[idx] = T; break; }
                if (MS.limit) { resLim[idx] = T; break; }
            }
        }
    }
    std::map<int, int> hist;
    for (size_t i = 0; i < reps.size(); i++) {
        unsigned m = reps[i]; std::string w;
        for (int p = 0; p < N; p++) w += ((m >> p) & 1) ? 'L' : 'R';
        if (resT[i] >= 0) { int Wst = 3 * resT[i] - l; hist[Wst]++; printf("%s T=%d W=%d\n", w.c_str(), resT[i], Wst); }
        else if (resLim[i]) { hist[-1]++; printf("%s LIMIT at T=%d\n", w.c_str(), resLim[i]); }
        else { hist[-2]++; printf("%s none<=f+%d\n", w.c_str(), extra); }
    }
    printf("N=%d a=%d b=%d l=%d f=%d necklaces=%zu  W histogram:", N, a, b, l, fl, reps.size());
    for (auto &kv : hist) printf(" %d:%d", kv.first, kv.second);
    printf("\n");
    return 0;
}
