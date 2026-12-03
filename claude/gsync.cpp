// Do the runs of the safe-subset automaton that start at different cuts of the same word merge?
// Reads the dump of lapgame4 (GSC1).  Random tight words of length LEN; a run starts at every cut that has a
// start state; at every later position the number of distinct states among the runs older than AGE is recorded.
// usage: gsync dumpfile LEN words seed [AGE=10]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <random>
#include <algorithm>
static inline bool tightL(int prev, int cur) { int h = cur / 3 + 1, g = cur % 3, hp = prev / 3 + 1; return g <= hp && hp <= g + h; }
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "rb"); if (!f) return 1;
    int LEN = atoi(argv[2]); int words = atoi(argv[3]); unsigned seed = (unsigned)atoi(argv[4]); int AGE = argc > 5 ? atoi(argv[5]) : 10;
    int hdr[6]; if (fread(hdr, sizeof(int), 6, f) != 6 || hdr[0] != 0x47534331) return 1;
    size_t nd = (size_t)hdr[1]; int LU = hdr[2], np = hdr[3];
    std::vector<int> trans(nd * 6); if (fread(trans.data(), sizeof(int), nd * 6, f) != nd * 6) return 1;
    std::unordered_map<unsigned long long, int> pref;
    for (int i = 0; i < np; i++) { char w[32]; int q; if (fread(w, 1, LU, f) != (size_t)LU || fread(&q, sizeof(int), 1, f) != 1) return 1; unsigned long long c = 0; for (int k = 0; k < LU; k++) c = c * 6 + (w[k] - 48); pref[c] = q; }
    fclose(f);
    std::mt19937 rng(seed);
    long long sum = 0, cnt = 0; int mx = 0; std::vector<long long> hist(64, 0); long long starts = 0, cuts = 0;
    for (int it = 0; it < words; it++) {
        std::vector<int> w(LEN); w[0] = rng() % 6; int k = 1;
        while (k < LEN) { int c = rng() % 6; if (!tightL(w[k - 1], c)) continue; w[k++] = c; }
        // runs: start position -> current state
        std::vector<std::pair<int, int> > runs;
        for (int j = 0; j < LEN; j++) {
            // advance the old runs over letter j
            for (auto &r : runs) r.second = trans[(size_t)r.second * 6 + w[j]];
            // a new run whose prefix ends at j
            if (j >= LU - 1) { unsigned long long c = 0; for (int q = 0; q < LU; q++) c = c * 6 + w[j - LU + 1 + q]; cuts++; auto e = pref.find(c); if (e != pref.end()) { runs.push_back(std::make_pair(j, e->second)); starts++; } }
            if (j >= LEN / 2) {
                std::unordered_set<int> ds; for (auto &r : runs) if (j - r.first >= AGE && r.second >= 0) ds.insert(r.second);
                int d = (int)ds.size(); sum += d; cnt++; if (d > mx) mx = d; hist[std::min(d, 63)]++;
            }
        }
    }
    printf("words %d of length %d: cuts with a start state %lld of %lld; distinct states among runs older than %d: mean %.2f, largest %d\n", words, LEN, starts, cuts, AGE, cnt ? (double)sum / cnt : 0.0, mx);
    printf("  distribution:"); for (int d = 0; d < 64; d++) if (hist[d]) printf(" %d:%lld", d, hist[d]); printf("\n");
    return 0;
}
