// Independent check of the cover statement: enumerate all tight block-free ring words (necklaces) with a
// right-movers and b left-movers (3 | b, even sum of h) and list those that contain no universal seam
// (cyclic factor from the seam file).
// usage: seamcheck seamfile a b [maxprint=20]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <unordered_set>
typedef unsigned long long u64;
static int A, B, L, BMOD = 0; static std::vector<std::unordered_set<u64> > fact; static std::vector<int> w; static long long total = 0, avoid = 0, printed = 0, maxprint = 20;
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static int ALLOWBLK = 0;
static inline bool block3(int a, int b, int c) { return !ALLOWBLK && b % 3 == 0 && c % 3 == 0 && a / 3 == b / 3 && b / 3 == c / 3; }
static void test() {
    if (!tightL(w[A - 1], w[0])) return;
    for (int i = 0; i < A; i++) if (block3(w[i], w[(i + 1) % A], w[(i + 2) % A])) return;
    int sg = 0, sh = 0; for (int i = 0; i < A; i++) { sg += w[i] % 3; sh += ((w[i] / 3 + 1 - BMOD) % 3 + 3) % 3; }
    if (sg != B || sg % 3 != BMOD || (sh & 1)) return;
    for (int r = 1; r < A; r++) { int c = 0; for (int i = 0; i < A && !c; i++) { int x = w[(r + i) % A], y = w[i]; if (x != y) c = x < y ? -1 : 1; } if (c < 0) return; }
    total++;
    for (int st = 0; st < A; st++) { u64 code = 0; for (int l = 1; l <= L && l <= A; l++) { code = code * 6 + w[(st + l - 1) % A]; if (!fact[l].empty() && fact[l].count(code)) return; } }
    avoid++;
    if (printed < maxprint) { printed++; printf("  no seam:"); for (int i = 0; i < A; i++) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3); printf("\n"); }
}
static void rec(int k, int sg) {
    if (sg > B || sg + 2 * (A - k) < B) return;
    if (k == A) { test(); return; }
    for (int c = 0; c < 6; c++) {
        if (k > 0 && (!tightL(w[k - 1], c) || c < w[0])) continue;
        if (k >= 2 && block3(w[k - 2], w[k - 1], c)) continue;
        w[k] = c; rec(k + 1, sg + c % 3);
    }
}
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r"); A = atoi(argv[2]); B = atoi(argv[3]); if (argc > 4) maxprint = atoll(argv[4]);
    BMOD = ((B % 3) + 3) % 3;
    if (argc > 5) ALLOWBLK = atoi(argv[5]);
    char buf[256]; int ls; L = 0; std::vector<std::string> fs;
    while (fscanf(f, "%255s %d", buf, &ls) == 2) { fs.push_back(buf); if ((int)strlen(buf) > L) L = (int)strlen(buf); }
    fclose(f);
    fact.assign(L + 1, std::unordered_set<u64>());
    for (auto &s : fs) { u64 c = 0; for (char ch : s) c = c * 6 + (ch - 48); fact[s.size()].insert(c); }
    w.assign(A, 0); rec(0, 0);
    printf("a=%d b=%d: rings %lld, without a universal seam %lld\n", A, B, total, avoid);
    return 0;
}
