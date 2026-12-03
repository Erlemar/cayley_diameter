// Ring scan with the automaton on safe subsets written by lapgame4 (dump format GSC1).
//
// For a ring (cyclic tight word) and a cut: the lap starts after the cut.  The first LU letters give the start
// state (table of prefixes), the automaton follows the next letters, and the last k letters (k = 0..LS) are an
// ending: the cut is accepted if the state before the ending contains a configuration from which the ending can
// be read so that the lap is complete.  A ring is accepted if some cut is.
//
// usage: gscan dumpfile a b [maxprint=0] [blocks=1] [random_count=0] [seed=1] [ringfile] [repeat=1]
//   ringfile: rings given as h;g tokens, one per line, each repeated `repeat` times (a and b are then ignored)
//   b < 0: every b with the right residue.  random_count > 0: that many random rings instead of all rings.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <random>
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
static int ALLOWBLK = 1;
static inline bool block3(int a, int b, int c) { return !ALLOWBLK && b % 3 == 0 && c % 3 == 0 && a / 3 == b / 3 && b / 3 == c / 3; }
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: gscan dumpfile a b [maxprint] [blocks] [random_count] [seed]\n"); return 1; }
    FILE *f = fopen(argv[1], "rb"); if (!f) { fprintf(stderr, "no dump\n"); return 1; }
    int A = atoi(argv[2]), SB = atoi(argv[3]); long long maxprint = argc > 4 ? atoll(argv[4]) : 0;
    if (argc > 5) ALLOWBLK = atoi(argv[5]);
    long long rnd = argc > 6 ? atoll(argv[6]) : 0; unsigned seed = argc > 7 ? (unsigned)atoi(argv[7]) : 1;
    int hdr[6]; if (fread(hdr, sizeof(int), 6, f) != 6 || (hdr[0] != 0x47534331 && hdr[0] != 0x47534332)) { fprintf(stderr, "bad dump\n"); return 1; }
    size_t nd = (size_t)hdr[1]; int LU = hdr[2], np = hdr[3], LS = hdr[4], BMOD = hdr[5];
    std::vector<int> trans(nd * 6); if (fread(trans.data(), sizeof(int), nd * 6, f) != nd * 6) return 1;
    if (hdr[0] == 0x47534332) { std::vector<int> info(nd * 3); if (fread(info.data(), sizeof(int), nd * 3, f) != nd * 3) return 1; }
    std::unordered_map<unsigned long long, int> pref;
    for (int i = 0; i < np; i++) { char w[32]; int q; if (fread(w, 1, LU, f) != (size_t)LU || fread(&q, sizeof(int), 1, f) != 1) return 1; unsigned long long c = 0; for (int k = 0; k < LU; k++) c = c * 6 + (w[k] - 48); pref[c] = q; }
    // endings: code -> bitset
    std::vector<std::unordered_map<unsigned long long, int> > endid(LS + 1); std::vector<std::vector<unsigned char> > fin;
    while (true) {
        int len; if (fread(&len, sizeof(int), 1, f) != 1) break;
        unsigned long long c = 0; for (int k = 0; k < len; k++) { unsigned char ch; if (fread(&ch, 1, 1, f) != 1) return 1; c = c * 6 + ch; }
        std::vector<unsigned char> bits((nd + 7) / 8); if (fread(bits.data(), 1, bits.size(), f) != bits.size()) return 1;
        endid[len][c] = (int)fin.size(); fin.push_back(std::move(bits));
    }
    fclose(f);
    printf("automaton: %zu states, start prefixes of length %d: %d, endings: %zu (up to %d letters), b = %d mod 3\n", nd, LU, np, fin.size(), LS, BMOD); fflush(stdout);
    const char *ringfile = argc > 8 ? argv[8] : nullptr; int REP = argc > 9 ? atoi(argv[9]) : 1;
    if (!ringfile && A < LU + LS) { printf("ring too short for this dump\n"); return 0; }
    std::vector<int> w(A > 0 ? A : 1, 0), st(2 * A + 2);
    long long total = 0, fail = 0, printed = 0, nostart = 0; std::vector<long long> hist(A + 1, 0);
    auto test = [&](const std::vector<int> &ww) {
        int good = 0; bool anystart = false;
        for (int r = 0; r < A; r++) {
            unsigned long long c = 0; for (int k = 0; k < LU; k++) c = c * 6 + ww[(r + k) % A];
            auto it = pref.find(c); if (it == pref.end()) continue;
            anystart = true;
            int q = it->second; bool acc = false;
            // letters r+LU .. r+A-1; before reading letter number t (t = LU..A) the state is q
            for (int t = LU; t <= A && !acc; t++) {
                int k = A - t;       // letters left
                if (k <= LS) {
                    unsigned long long cu = 0; for (int i = 0; i < k; i++) cu = cu * 6 + ww[(r + t + i) % A];
                    auto e = endid[k].find(cu);
                    if (e != endid[k].end() && ((fin[e->second][q >> 3] >> (q & 7)) & 1)) acc = true;
                }
                if (t < A) { q = trans[(size_t)q * 6 + ww[(r + t) % A]]; if (q < 0) break; }
            }
            if (acc) good++;
        }
        total++; hist[good]++;
        if (!good) { fail++; if (!anystart) nostart++; if (printed < maxprint) { printed++; printf("  no accepted cut:"); int sg = 0; for (int i = 0; i < A; i++) { printf(" %d;%d", ww[i] / 3 + 1, ww[i] % 3); sg += ww[i] % 3; } printf("   (b=%d)%s\n", sg, anystart ? "" : " no safe start"); } }
    };
    if (ringfile) {
        FILE *fr = fopen(ringfile, "r"); char line[4096];
        while (fr && fgets(line, sizeof(line), fr)) {
            std::vector<int> base; for (char *p = line; *p; p++) if (*p == ';' && p > line && p[1]) base.push_back((p[-1] - 48 - 1) * 3 + (p[1] - 48));
            if (base.empty()) continue;
            A = (int)base.size() * REP; w.assign(A, 0); for (int i = 0; i < A; i++) w[i] = base[i % base.size()];
            if ((int)hist.size() < A + 1) hist.resize(A + 1, 0);
            test(w);
        }
        if (fr) fclose(fr);
    } else if (rnd > 0) {
        std::mt19937 rng(seed); long long made = 0;
        while (made < rnd) {
            w[0] = rng() % 6; int k = 1; bool ok = true;
            while (k < A) { int c = rng() % 6; if (!tightL(w[k - 1], c)) continue; w[k++] = c; }
            if (!tightL(w[A - 1], w[0])) continue;
            int sg = 0; for (int i = 0; i < A; i++) sg += w[i] % 3;
            if (((sg % 3) + 3) % 3 != BMOD) continue;
            if (SB >= 0 && sg != SB) continue;
            for (int i = 0; i < A && ok; i++) if (block3(w[i], w[(i + 1) % A], w[(i + 2) % A])) ok = false;
            if (!ok) continue;
            test(w); made++;
        }
    } else {
        std::vector<int> idx(A, -1); int k = 0;
        while (k >= 0) {
            idx[k]++;
            if (idx[k] > 5) { idx[k] = -1; k--; continue; }
            int c = idx[k];
            if (k > 0 && (!tightL(w[k - 1], c) || c < w[0])) continue;
            if (k >= 2 && block3(w[k - 2], w[k - 1], c)) continue;
            w[k] = c;
            if (k < A - 1) { k++; continue; }
            if (!tightL(w[A - 1], w[0])) continue;
            bool okr = true; for (int i = 0; i < A && okr; i++) if (block3(w[i], w[(i + 1) % A], w[(i + 2) % A])) okr = false;
            if (!okr) continue;
            int sg = 0; for (int i = 0; i < A; i++) sg += w[i] % 3;
            if (((sg % 3) + 3) % 3 != BMOD) continue;
            if (SB >= 0 && sg != SB) continue;
            bool canon = true;
            for (int r = 1; r < A && canon; r++) { int cmp = 0; for (int i = 0; i < A && !cmp; i++) { int x = w[(r + i) % A], y = w[i]; if (x != y) cmp = x < y ? -1 : 1; } if (cmp < 0) canon = false; }
            if (!canon) continue;
            test(w);
        }
    }
    printf("a=%d b=%d: rings %lld, without an accepted cut %lld (of these without any safe start %lld)\n", A, SB, total, fail, nostart);
    printf("  accepted cuts -> rings:"); for (int kk = 0; kk < (int)hist.size(); kk++) if (hist[kk]) printf(" %d:%lld", kk, hist[kk]); printf("\n");
    return 0;
}
