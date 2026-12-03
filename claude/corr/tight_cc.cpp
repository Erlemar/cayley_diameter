// Compiled version of tight_cycles.py for large graphs: the tight edges of a verified potential that survive the
// removal of vertices without a tight edge in or out.  Writes the surviving windows to OUT.
// Edge of a window w (N digits): from w[0..N-2] to w[1..N-1], cost DEN * (last digit mod 3) - NUM;
// the certificate says H[to] - H[from] >= cost; tight means equality.
// usage: tight_cc windows potential N NUM DEN out.txt
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <algorithm>
typedef uint64_t u64;
int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: tight_cc windows potential N NUM DEN out%c", 10); return 1; }
    const int N = atoi(argv[3]), NUM = atoi(argv[4]), DEN = atoi(argv[5]);
    std::vector<std::pair<u64, int> > H; { FILE *f = fopen(argv[2], "r"); char b[128]; long long v;
        while (fscanf(f, "%100s %lld", b, &v) == 2) { if ((int)strlen(b) != N - 1) continue; u64 c = 0; for (int i = 0; i < N - 1; i++) c = c * 6 + (b[i] - 48); H.push_back(std::make_pair(c, (int)v)); } fclose(f); }
    std::sort(H.begin(), H.end());
    auto pot = [&](u64 c) -> long long { auto it = std::lower_bound(H.begin(), H.end(), std::make_pair(c, INT32_MIN)); return (it != H.end() && it->first == c) ? it->second : 0; };
    u64 TOP = 1; for (int i = 0; i < N - 2; i++) TOP *= 6;
    std::vector<std::pair<u64, u64> > T; long long total = 0, viol = 0; { FILE *f = fopen(argv[1], "r"); char b[128];
        while (fscanf(f, "%100s", b) == 1) { if ((int)strlen(b) != N) continue; total++; u64 a = 0; for (int i = 0; i < N - 1; i++) a = a * 6 + (b[i] - 48); int l = b[N - 1] - 48; u64 c = (a % TOP) * 6 + l;
            long long d = pot(c) - pot(a) - ((long long)DEN * (l % 3) - NUM); if (d < 0) viol++; if (d == 0) T.push_back(std::make_pair(a, c)); } fclose(f); }
    printf("windows %lld, violated %lld, tight %zu%c", total, viol, T.size(), 10); fflush(stdout);
    // vertex ids
    std::vector<u64> V; V.reserve(T.size() * 2); for (auto &e : T) { V.push_back(e.first); V.push_back(e.second); } std::sort(V.begin(), V.end()); V.erase(std::unique(V.begin(), V.end()), V.end());
    const size_t nv = V.size(); auto id = [&](u64 c) { return (unsigned)(std::lower_bound(V.begin(), V.end(), c) - V.begin()); };
    std::vector<std::pair<unsigned, unsigned> > E(T.size()); for (size_t i = 0; i < T.size(); i++) E[i] = std::make_pair(id(T[i].first), id(T[i].second)); std::vector<std::pair<u64, u64> >().swap(T);
    std::vector<unsigned> outd(nv, 0), ind(nv, 0); for (auto &e : E) { outd[e.first]++; ind[e.second]++; }
    std::vector<u64> so(nv + 1, 0), si(nv + 1, 0); for (size_t i = 0; i < nv; i++) { so[i + 1] = so[i] + outd[i]; si[i + 1] = si[i] + ind[i]; }
    std::vector<unsigned> ao(E.size()), ai(E.size()); { std::vector<u64> po(so.begin(), so.end() - 1), pi(si.begin(), si.end() - 1); for (auto &e : E) { ao[po[e.first]++] = e.second; ai[pi[e.second]++] = e.first; } }
    std::vector<char> dead(nv, 0); std::vector<unsigned> st; for (size_t i = 0; i < nv; i++) if (!outd[i] || !ind[i]) { dead[i] = 1; st.push_back((unsigned)i); }
    while (!st.empty()) { unsigned v = st.back(); st.pop_back();
        for (u64 k = so[v]; k < so[v + 1]; k++) { unsigned u = ao[k]; if (!dead[u] && --ind[u] == 0) { dead[u] = 1; st.push_back(u); } }
        for (u64 k = si[v]; k < si[v + 1]; k++) { unsigned u = ai[k]; if (!dead[u] && --outd[u] == 0) { dead[u] = 1; st.push_back(u); } } }
    long long left = 0, states = 0, maxo = 0; for (size_t i = 0; i < nv; i++) if (!dead[i]) { states++; if (outd[i] > maxo) maxo = outd[i]; }
    FILE *fo = fopen(argv[6], "w"); char s[40];
    for (auto &e : E) { if (dead[e.first] || dead[e.second]) continue; left++; u64 x = V[e.first]; for (int k = N - 2; k >= 0; k--) { s[k] = (char)(48 + x % 6); x /= 6; } s[N - 1] = (char)(48 + V[e.second] % 6); s[N] = 10; fwrite(s, 1, N + 1, fo); }
    fclose(fo);
    printf("after pruning: vertices %lld, tight edges %lld, largest out-degree %lld%c", states, left, maxo, 10);
    return 0;
}
