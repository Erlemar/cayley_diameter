// Enumerate tight block-free ring words (necklaces) and test every rotation on a one-lap automaton.
// usage: ringscan dfafile a b maxprint [letters=012345]     (b < 0: any b divisible by 3)
// A ring is a cyclic word of letters (h-1)*3+g; reading order = the order of the lap.  Counted: rings with
// sum of gaps = b, 3 | b, even sum of h.  Reported: rings with no accepted rotation.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
static int A, B; static std::vector<int> acc, par, tr; static int nd;
static std::vector<int> w; static long long total = 0, fail = 0, printed = 0, maxprint = 0;
static std::vector<int> LET;
static inline bool tight(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static inline bool block3(int a, int b, int c) { return b % 3 == 0 && c % 3 == 0 && a / 3 == b / 3 && b / 3 == c / 3; }
static std::vector<long long> hist;      // number of accepted rotations
static void test() {
    // cyclic checks
    if (!tight(w[A - 1], w[0])) return;
    for (int i = 0; i < A; i++) if (block3(w[i], w[(i + 1) % A], w[(i + 2) % A])) return;
    int sg = 0, sh = 0; for (int i = 0; i < A; i++) { sg += w[i] % 3; sh += w[i] / 3 + 1; }
    if (sg % 3 || (sh & 1)) return;
    if (B >= 0 && sg != B) return;
    // canonical rotation (least), count each necklace once
    for (int r = 1; r < A; r++) { int c = 0; for (int i = 0; i < A && !c; i++) { int x = w[(r + i) % A], y = w[i]; if (x != y) c = x < y ? -1 : 1; } if (c < 0) return; }
    total++;
    int good = 0;
    for (int r = 0; r < A; r++) {
        int q = 0; for (int i = 0; i < A && q >= 0; i++) q = tr[(size_t)q * 6 + w[(r + i) % A]];
        if (q >= 0 && par[q] == 0 && acc[q]) good++;
    }
    if ((int)hist.size() <= good) hist.resize(good + 1, 0);
    hist[good]++;
    if (!good) { fail++; if (printed < maxprint) { printed++; printf("  no origin:"); for (int i = 0; i < A; i++) printf(" %d;%d", w[i] / 3 + 1, w[i] % 3); printf("   (b=%d)\n", sg); } }
}
static void rec(int k) {
    if (k == A) { test(); return; }
    for (int c : LET) {
        if (k > 0 && !tight(w[k - 1], c)) continue;
        if (k >= 2 && block3(w[k - 2], w[k - 1], c)) continue;
        if (k > 0 && c < w[0]) continue;          // the first letter is the least letter of a canonical word
        w[k] = c; rec(k + 1);
    }
}
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r"); A = atoi(argv[2]); B = atoi(argv[3]); maxprint = atoll(argv[4]);
    for (const char *p = argc > 5 ? argv[5] : "012345"; *p; p++) LET.push_back(*p - 48);
    if (fscanf(f, "%d", &nd) != 1) return 1;
    acc.resize(nd); par.resize(nd); tr.resize((size_t)nd * 6);
    for (int i = 0; i < nd; i++) { if (fscanf(f, "%d %d", &acc[i], &par[i]) != 2) return 1; for (int l = 0; l < 6; l++) if (fscanf(f, "%d", &tr[(size_t)i * 6 + l]) != 1) return 1; }
    fclose(f);
    w.assign(A, 0); rec(0);
    printf("a=%d b=%d: rings %lld, without an accepted origin %lld\n", A, B, total, fail);
    printf("  accepted origins -> rings:"); for (size_t k = 0; k < hist.size(); k++) if (hist[k]) printf(" %zu:%lld", k, hist[k]); printf("\n");
    return 0;
}
