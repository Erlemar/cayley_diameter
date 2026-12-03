// Structure of the automaton on safe subsets (dump GSC2 of lapgame4).
//   A  projection: forget the sum of g, keep (subset, h_prev); the transitions must not depend on the sum of g
//   B  recurrent states: those that are reached by arbitrarily long words
//   C  synchronisation: for a word w, F(w) = set of projected states reached by reading w from ANY state.
//      The automaton is definite if F(w) is a single state for all long w.  A depth-first walk over words stops a
//      branch when F(w) has one element; words still not synchronised at depth SMAX are reported.
// usage: ganalyze dumpfile [SMAX=16] [show=10]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
typedef unsigned long long u64;
static size_t nd; static int P;
static std::vector<int> ptrans; static std::vector<int> plasth;
static int SMAX = 16; static long long shown = 0, maxshow = 10;
static std::vector<long long> leaves, alive, sumsize; static long long unsync = 0;
static std::vector<int> word;
static void dfs(const std::vector<int> &F, int depth) {
    if ((int)alive.size() <= depth) { alive.resize(depth + 1, 0); leaves.resize(depth + 1, 0); sumsize.resize(depth + 1, 0); }
    alive[depth]++; sumsize[depth] += (long long)F.size();
    if (F.size() <= 1) { leaves[depth]++; return; }
    if (depth >= SMAX) {
        unsync++;
        if (shown < maxshow) { shown++; printf("  not synchronised after %d letters (%zu states):", depth, F.size()); for (int l : word) printf(" %d;%d", l / 3 + 1, l % 3); printf("\n"); }
        return;
    }
    for (int letter = 0; letter < 6; letter++) {
        std::vector<int> G; G.reserve(F.size());
        for (int p : F) { int t = ptrans[(size_t)p * 6 + letter]; if (t >= 0) G.push_back(t); }
        if (G.empty()) continue;
        std::sort(G.begin(), G.end()); G.erase(std::unique(G.begin(), G.end()), G.end());
        word.push_back(letter); dfs(G, depth + 1); word.pop_back();
    }
}
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "rb"); if (!f) return 1;
    if (argc > 2) SMAX = atoi(argv[2]);
    if (argc > 3) maxshow = atoll(argv[3]);
    int hdr[6]; if (fread(hdr, sizeof(int), 6, f) != 6 || hdr[0] != 0x47534332) { fprintf(stderr, "need a GSC2 dump\n"); return 1; }
    nd = (size_t)hdr[1];
    std::vector<int> trans(nd * 6); if (fread(trans.data(), sizeof(int), nd * 6, f) != nd * 6) return 1;
    std::vector<int> info(nd * 3); if (fread(info.data(), sizeof(int), nd * 3, f) != nd * 3) return 1;
    fclose(f);
    // A
    std::unordered_map<u64, int> pmap; std::vector<int> pid(nd);
    for (size_t q = 0; q < nd; q++) { u64 k = (u64)info[q * 3] * 4 + info[q * 3 + 1]; auto it = pmap.find(k); if (it == pmap.end()) { int v = (int)pmap.size(); pmap[k] = v; pid[q] = v; plasth.push_back(info[q * 3 + 1]); } else pid[q] = it->second; }
    P = (int)pmap.size(); ptrans.assign((size_t)P * 6, -2); long long incons = 0;
    for (size_t q = 0; q < nd; q++) for (int l = 0; l < 6; l++) { int t = trans[q * 6 + l]; int pt = t < 0 ? -1 : pid[t]; int &slot = ptrans[(size_t)pid[q] * 6 + l]; if (slot == -2) slot = pt; else if (slot != pt) incons++; }
    for (auto &x : ptrans) if (x == -2) x = -1;
    printf("states %zu, projected states %d, transitions that depend on the sum of g: %lld\n", nd, P, incons); fflush(stdout);
    // B
    std::vector<int> indeg(P, 0); for (int p = 0; p < P; p++) for (int l = 0; l < 6; l++) { int t = ptrans[(size_t)p * 6 + l]; if (t >= 0) indeg[t]++; }
    std::vector<char> gone(P, 0); std::vector<int> st; for (int p = 0; p < P; p++) if (!indeg[p]) st.push_back(p);
    int ngone = 0;
    while (!st.empty()) { int p = st.back(); st.pop_back(); gone[p] = 1; ngone++; for (int l = 0; l < 6; l++) { int t = ptrans[(size_t)p * 6 + l]; if (t >= 0 && !gone[t] && --indeg[t] == 0) st.push_back(t); } }
    printf("recurrent projected states: %d (transient %d)\n", P - ngone, ngone); fflush(stdout);
    // C
    std::vector<int> F(P); for (int p = 0; p < P; p++) F[p] = p;
    dfs(F, 0);
    printf("synchronisation tree (start: all projected states):\n");
    for (size_t d = 0; d < alive.size(); d++) printf("  depth %zu: words %lld, synchronised here %lld, mean set size %.1f\n", d, alive[d], leaves[d], alive[d] ? (double)sumsize[d] / alive[d] : 0.0);
    printf("words not synchronised at depth %d: %lld\n", SMAX, unsync);
    return 0;
}
