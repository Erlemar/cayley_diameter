// weakmono: is the distance in the wrapped 4-cycle graph monotone in the weak order of minimal lifts?
// For every permutation p of Z_n (p[i] = target of the token at position i): d(p) by BFS, L(p) = length of a minimal
// lift.  A cover is p -> p' = p with the tokens at two neighbouring positions (mod n) exchanged, when L(p') = L(p) + 1.
// Reports the covers with d(p) > d(p'), the maximal elements (no cover upwards) and where the largest d sits.
// usage: weakmono n [show]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
static int n; static long long fact[16];
static long long rankp(const int *p) { long long r = 0; for (int i = 0; i < n; i++) { int c = 0; for (int j = i + 1; j < n; j++) if (p[j] < p[i]) c++; r += c * fact[n - 1 - i]; } return r; }
static void unrank(long long r, int *p) { int used[16] = {0}; for (int i = 0; i < n; i++) { int c = (int)(r / fact[n - 1 - i]); r %= fact[n - 1 - i]; for (int v = 0; v < n; v++) if (!used[v]) { if (c == 0) { p[i] = v; used[v] = 1; break; } c--; } } }
static int floordiv(int a, int b) { int q = a / b; if ((a % b != 0) && ((a < 0) != (b < 0))) q--; return q; }
static int minlift(const int *p, int *dsp) {
    int r[16], idx[16]; int s = 0; for (int i = 0; i < n; i++) { r[i] = ((p[i] - i) % n + n) % n; s += r[i]; idx[i] = i; }
    int b = s / n; std::sort(idx, idx + n, [&](int x, int y) { return r[x] > r[y] || (r[x] == r[y] && x < y); });
    for (int i = 0; i < n; i++) dsp[i] = r[i]; for (int k = 0; k < b; k++) dsp[idx[k]] -= n;
    int L = 0; for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) { int q = floordiv((j + dsp[j]) - (i + dsp[i]), n); L += q < 0 ? -q : q; }
    return L;
}
int main(int argc, char **argv) {
    n = atoi(argv[1]); int show = argc > 2 ? atoi(argv[2]) : 0;
    fact[0] = 1; for (int i = 1; i < 16; i++) fact[i] = fact[i - 1] * i;
    long long N = fact[n]; std::vector<signed char> dist(N, -1); std::vector<long long> q; q.reserve(N);
    { int id[16]; for (int i = 0; i < n; i++) id[i] = i; long long r0 = rankp(id); dist[r0] = 0; q.push_back(r0); }
    for (size_t h = 0; h < q.size(); h++) { int p[16], t[16]; unrank(q[h], p); int d = dist[q[h]];
        for (int i = 0; i < n; i++) for (int dir = 0; dir < 2; dir++) { memcpy(t, p, sizeof(int) * n); int a = i, b2 = (i + 1) % n, c = (i + 2) % n, e = (i + 3) % n;
            if (dir == 0) { int x = t[a]; t[a] = t[b2]; t[b2] = t[c]; t[c] = t[e]; t[e] = x; } else { int x = t[e]; t[e] = t[c]; t[c] = t[b2]; t[b2] = t[a]; t[a] = x; }
            long long r = rankp(t); if (dist[r] < 0) { dist[r] = (signed char)(d + 1); q.push_back(r); } } }
    int D = 0; for (long long r = 0; r < N; r++) if (dist[r] > D) D = dist[r];
    std::vector<unsigned char> Lv(N); for (long long r = 0; r < N; r++) { int p[16], dsp[16]; unrank(r, p); Lv[r] = (unsigned char)minlift(p, dsp); }
    long long covers = 0, viol = 0, viol2 = 0, maximal = 0, maxD = 0, maxDmaximal = 0; int worst = 0; long long hist[8] = {0};
    std::vector<long long> shown;
    for (long long r = 0; r < N; r++) { int p[16], t[16]; unrank(r, p); bool up = false; if (dist[r] == D) maxD++;
        for (int i = 0; i < n; i++) { memcpy(t, p, sizeof(int) * n); int j = (i + 1) % n; std::swap(t[i], t[j]); long long r2 = rankp(t);
            if (Lv[r2] == Lv[r] + 1) { up = true; covers++; int df = dist[r] - dist[r2]; if (df > 0) { viol++; if (df > worst) worst = df; if (df < 8) hist[df]++; if (show && (int)shown.size() < show) { shown.push_back(r); printf("  violation: p ="); for (int k = 0; k < n; k++) printf(" %d", p[k]); printf("  L %d d %d; exchange at %d gives L %d d %d%c", Lv[r], dist[r], i, Lv[r2], dist[r2], 10); } } } }
        if (!up) { maximal++; if (dist[r] == D) maxDmaximal++; }
        if (dist[r] == D && up) viol2++; }
    printf("n %d: diameter %d, covers %lld, covers with d(lower) > d(upper): %lld (largest drop %d; by size:", n, D, covers, viol, worst); for (int i = 1; i < 8; i++) if (hist[i]) printf(" %d:%lld", i, hist[i]);
    printf(")%c  maximal elements %lld of %lld; elements at distance D: %lld, of them maximal %lld, not maximal %lld%c", 10, maximal, N, maxD, maxDmaximal, viol2, 10);
    return 0;
}
