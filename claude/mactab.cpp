// mactab: exact cost of local rearrangements on a line, for the macro edges of the clean-state search.
// A window of w <= 6 neighbouring tokens (types: 1 = right-mover, 0 = left-mover) is rearranged so that tokens of the
// same type keep their order and no right-mover moves to the left.  The cost is the exact distance in the graph of
// 4-cycles on four neighbouring positions of a line of 10 positions, in which the window starts at position SP
// (default 2); the other tokens are spectators and return to their places.
// output lines: w before after cost      (before, after = type strings)
// usage: mactab [SP=2] > macro_table.txt
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
static const int n = 10; static long long fact[16];
static long long rankp(const int *p) { long long r = 0; for (int i = 0; i < n; i++) { int c = 0; for (int j = i + 1; j < n; j++) if (p[j] < p[i]) c++; r += c * fact[n - 1 - i]; } return r; }
static void unrank(long long r, int *p) { int used[16] = {0}; for (int i = 0; i < n; i++) { int c = (int)(r / fact[n - 1 - i]); r %= fact[n - 1 - i]; for (int v = 0; v < n; v++) if (!used[v]) { if (c == 0) { p[i] = v; used[v] = 1; break; } c--; } } }
int main(int argc, char **argv) {
    int SP = argc > 1 ? atoi(argv[1]) : 2;
    fact[0] = 1; for (int i = 1; i < 16; i++) fact[i] = fact[i - 1] * i;
    long long N = fact[n]; std::vector<signed char> dist(N, -1); std::vector<int> q; q.reserve(N);
    { int id[16]; for (int i = 0; i < n; i++) id[i] = i; long long r0 = rankp(id); dist[r0] = 0; q.push_back((int)r0); }
    for (size_t h = 0; h < q.size(); h++) { int p[16], t[16]; unrank(q[h], p); int d = dist[q[h]];
        for (int i = 0; i + 3 < n; i++) for (int dir = 0; dir < 2; dir++) { memcpy(t, p, sizeof(int) * n);
            if (dir == 0) { int x = t[i]; t[i] = t[i + 1]; t[i + 1] = t[i + 2]; t[i + 2] = t[i + 3]; t[i + 3] = x; } else { int x = t[i + 3]; t[i + 3] = t[i + 2]; t[i + 2] = t[i + 1]; t[i + 1] = t[i]; t[i] = x; }
            long long r = rankp(t); if (dist[r] < 0) { dist[r] = (signed char)(d + 1); q.push_back((int)r); } } }
    for (int w = 2; w <= 6; w++) { if (SP + w > n) continue;
        for (int B = 0; B < (1 << w); B++) for (int A = 0; A < (1 << w); A++) { if (A == B || __builtin_popcount(A) != __builtin_popcount(B)) continue;
            // bit j of the mask = type of the token at window place j (1 = right-mover)
            int rpos[8], lpos[8], nr = 0, nl = 0; for (int j = 0; j < w; j++) { if ((B >> j) & 1) rpos[nr++] = j; else lpos[nl++] = j; }
            int arr[16]; for (int i = 0; i < n; i++) arr[i] = i; int ir = 0, il = 0; bool ok = true;
            for (int j = 0; j < w; j++) { if ((A >> j) & 1) { if (j < rpos[ir]) ok = false; arr[SP + j] = SP + rpos[ir++]; } else arr[SP + j] = SP + lpos[il++]; }
            if (!ok) continue;
            int d = dist[rankp(arr)];
            char sb[8], sa[8]; for (int j = 0; j < w; j++) { sb[j] = (char)(48 + ((B >> j) & 1)); sa[j] = (char)(48 + ((A >> j) & 1)); } sb[w] = 0; sa[w] = 0;
            printf("%d %s %s %d%c", w, sb, sa, d, 10); } }
    return 0;
}
