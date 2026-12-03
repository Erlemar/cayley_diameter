// extremal: which permutations are at the largest distance?  For every permutation of Z_n: d by BFS, the minimal lift
// (the tokens with the largest displacements to the right are typed left), its length L, the number s of same-type
// crossings and the type (a, b).  Prints, for the distances D, D - 1, D - 2: how many elements have s = 0 (rings) and
// s > 0, and the range of the waste 3 d - L against the room X - L + 4.
// usage: extremal n
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <map>
static int n; static long long fact[16];
static long long rankp(const int *p) { long long r = 0; for (int i = 0; i < n; i++) { int c = 0; for (int j = i + 1; j < n; j++) if (p[j] < p[i]) c++; r += c * fact[n - 1 - i]; } return r; }
static void unrank(long long r, int *p) { int used[16] = {0}; for (int i = 0; i < n; i++) { int c = (int)(r / fact[n - 1 - i]); r %= fact[n - 1 - i]; for (int v = 0; v < n; v++) if (!used[v]) { if (c == 0) { p[i] = v; used[v] = 1; break; } c--; } } }
static int floordiv(int a, int b) { int q = a / b; if ((a % b != 0) && ((a < 0) != (b < 0))) q--; return q; }
// minimal lift; returns L, sets s = same-type crossings, bb = number of left-typed tokens
static int minlift(const int *p, int &s, int &bb) {
    int r[16], idx[16], dsp[16], ty[16]; int sum = 0; for (int i = 0; i < n; i++) { r[i] = ((p[i] - i) % n + n) % n; sum += r[i]; idx[i] = i; }
    int b = sum / n; std::sort(idx, idx + n, [&](int x, int y) { return r[x] > r[y] || (r[x] == r[y] && x < y); });
    for (int i = 0; i < n; i++) { dsp[i] = r[i]; ty[i] = 0; } for (int k = 0; k < b; k++) { dsp[idx[k]] -= n; ty[idx[k]] = 1; }
    int L = 0; s = 0; for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) { int q = floordiv((j + dsp[j]) - (i + dsp[i]), n); int c = q < 0 ? -q : q; L += c; if (c && ty[i] == ty[j]) s += c; }
    bb = b; return L;
}
int main(int argc, char **argv) {
    n = atoi(argv[1]);
    fact[0] = 1; for (int i = 1; i < 16; i++) fact[i] = fact[i - 1] * i;
    long long N = fact[n]; std::vector<signed char> dist(N, -1); std::vector<int> q; q.reserve(N);
    { int id[16]; for (int i = 0; i < n; i++) id[i] = i; long long r0 = rankp(id); dist[r0] = 0; q.push_back((int)r0); }
    for (size_t h = 0; h < q.size(); h++) { int p[16], t[16]; unrank(q[h], p); int d = dist[q[h]];
        for (int i = 0; i < n; i++) for (int dir = 0; dir < 2; dir++) { memcpy(t, p, sizeof(int) * n); int a = i, b2 = (i + 1) % n, c = (i + 2) % n, e = (i + 3) % n;
            if (dir == 0) { int x = t[a]; t[a] = t[b2]; t[b2] = t[c]; t[c] = t[e]; t[e] = x; } else { int x = t[e]; t[e] = t[c]; t[c] = t[b2]; t[b2] = t[a]; t[a] = x; }
            long long r = rankp(t); if (dist[r] < 0) { dist[r] = (signed char)(d + 1); q.push_back((int)r); } } }
    int D = 0; for (long long r = 0; r < N; r++) if (dist[r] > D) D = dist[r];
    int X = n * n / 4; printf("n %d, X %d, diameter %d, bound floor((X+4)/3) = %d%c", n, X, D, (X + 4) / 3, 10);
    // for the distances D, D-1, D-2: histogram of (ring or not, room - waste)
    for (int dd = D; dd >= D - 2 && dd > 0; dd--) { std::map<std::pair<int, int>, long long> hist; long long cnt[2] = {0, 0}; int minL[2] = {999, 999};
        for (long long r = 0; r < N; r++) { if (dist[r] != dd) continue; int p[16]; unrank(r, p); int s, bb; int L = minlift(p, s, bb); int k = s > 0 ? 1 : 0; cnt[k]++; if (L < minL[k]) minL[k] = L;
            int room = X - L + 4 - (3 * dd - L); hist[std::make_pair(k, room)]++; }
        printf("distance %d: without same-type crossings %lld (least L %d), with same-type crossings %lld (least L %d)%c", dd, cnt[0], minL[0], cnt[1], minL[1], 10);
        if (dd == D && cnt[0] + cnt[1] <= 200) for (long long r = 0; r < N; r++) { if (dist[r] != dd) continue; int p[16]; unrank(r, p); int s2, bb; int L = minlift(p, s2, bb); printf("   "); for (int i = 0; i < n; i++) printf(" %d", p[i]); printf("   L %d, same-type crossings %d, left-typed %d%c", L, s2, bb, 10); }
        printf("    slack X + 4 - 3d = %d for all of them%c", X + 4 - 3 * dd, 10); }
    // the largest waste by number of same-type crossings and by X - L
    std::map<int, int> worst;      // key = (X - L) -> largest waste
    std::map<int, int> worstS;
    for (long long r = 0; r < N; r++) { int p[16]; unrank(r, p); int s, bb; int L = minlift(p, s, bb); int w = 3 * dist[r] - L; int k = X - L; if (!worst.count(k) || worst[k] < w) worst[k] = w; if (s > 0) { if (!worstS.count(k) || worstS[k] < w) worstS[k] = w; } }
    printf("largest waste 3d - L by X - L (all elements / elements with same-type crossings), room = X - L + 4:%c", 10);
    for (auto &e : worst) printf("  X-L %d: %d / %d (room %d)%c", e.first, e.second, worstS.count(e.first) ? worstS[e.first] : -1, e.first + 4, 10);
    return 0;
}
