// Ballot origin test for a one-lap automaton (dump of lapfam2: nd, then per state "acc par t0..t5").
// Language: tight block-free words (cyclically valid at the junction) with even sum of h, whose prefix sums of
// (gap - 1) are never negative and whose total is 0.  The counter is capped at C: above C it is "high" and a
// step down from "high" may lead to C or stay high (so the tested language is a superset).
// Reports whether every such word is accepted from its first letter, and the shortest rejected words.
// usage: ballot dfafile C [maxshow=5] [minlen=0]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <queue>
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static inline bool block3(int a, int b, int c) { return b % 3 == 0 && c % 3 == 0 && a / 3 == b / 3 && b / 3 == c / 3; }
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r"); int C = atoi(argv[2]); int maxshow = argc > 3 ? atoi(argv[3]) : 5; int minlen = argc > 4 ? atoi(argv[4]) : 0;
    int nd; if (fscanf(f, "%d", &nd) != 1) return 1;
    std::vector<int> acc(nd), par(nd), tr((size_t)nd * 6);
    for (int i = 0; i < nd; i++) { if (fscanf(f, "%d %d", &acc[i], &par[i]) != 2) return 1; for (int l = 0; l < 6; l++) if (fscanf(f, "%d", &tr[(size_t)i * 6 + l]) != 1) return 1; }
    fclose(f);
    int NCNT = C + 2;                      // 0..C, C+1 = high
    // product state: (dfa state, counter, first letter f1 (0..5), second letter f2 (0..6, 6 = none), last two letters l1 l2)
    // the last letters are implied by the dfa state only partly, so they are kept: l2 = last, l1 = one before (6 = none)
    // key = ((((q * NCNT + c) * 6 + f1) * 7 + f2) * 7 + l1) * 6 + l2
    auto key = [&](int q, int c, int f1, int f2, int l1, int l2) { return (((((long long)q * NCNT + c) * 6 + f1) * 7 + f2) * 7 + l1) * 6 + l2; };
    long long total = (long long)nd * NCNT * 6 * 7 * 7 * 6;
    std::vector<int> parent; std::vector<long long> keys; std::vector<unsigned char> plet;
    std::vector<unsigned char> seen((size_t)((total + 7) / 8), 0);
    auto test_set = [&](long long k) { bool was = seen[k >> 3] & (1 << (k & 7)); seen[k >> 3] |= (unsigned char)(1 << (k & 7)); return was; };
    struct Node { int q, c, f1, f2, l1, l2, len; };
    std::vector<Node> nodes;
    for (int l = 0; l < 6; l++) {
        int g = l % 3; if (g - 1 < 0) continue;             // first prefix sum must be >= 0
        int q = tr[l]; if (q < 0) continue;
        int c = g - 1; long long k = key(q, c, l, 6, 6, l);
        if (!test_set(k)) { nodes.push_back({q, c, l, 6, 6, l, 1}); parent.push_back(-1); plet.push_back((unsigned char)l); }
    }
    long long bad = 0; int shown = 0; long long finals = 0;
    for (size_t head = 0; head < nodes.size(); head++) {
        Node x = nodes[head];
        // final test: counter 0, even parity, junction last -> first valid
        if (x.c == 0 && par[x.q] == 0 && x.len >= 3 && x.len >= minlen) {
            bool okj = tightL(x.l2, x.f1) && !block3(x.l1, x.l2, x.f1) && !block3(x.l2, x.f1, x.f2);
            if (okj) {
                finals++;
                if (!acc[x.q]) {
                    bad++;
                    if (shown < maxshow) {
                        shown++; std::string w; int v = (int)head; std::vector<int> ls;
                        while (v >= 0) { ls.push_back(plet[v]); v = parent[v]; }
                        printf("  rejected (%d letters):", x.len);
                        for (int i = (int)ls.size() - 1; i >= 0; i--) printf(" %d;%d", ls[i] / 3 + 1, ls[i] % 3);
                        printf("\n");
                    }
                }
            }
        }
        for (int l = 0; l < 6; l++) {
            int q = tr[(size_t)x.q * 6 + l]; if (q < 0) continue;
            int d = l % 3 - 1;
            int cands[2], nc = 0;
            if (x.c <= C) { int c2 = x.c + d; if (c2 < 0) continue; cands[nc++] = c2 > C ? C + 1 : c2; }
            else { if (d >= 0) cands[nc++] = C + 1; else { cands[nc++] = C + 1; cands[nc++] = C; } }
            int f2 = x.f2 == 6 ? l : x.f2;
            for (int i = 0; i < nc; i++) {
                long long k = key(q, cands[i], x.f1, f2, x.l2, l);
                if (!test_set(k)) { nodes.push_back({q, cands[i], x.f1, f2, x.l2, l, x.len + 1}); parent.push_back((int)head); plet.push_back((unsigned char)l); }
            }
        }
    }
    printf("cap %d: product states %zu, final states %lld, rejected final states %lld\n", C, nodes.size(), finals, bad);
    return 0;
}
