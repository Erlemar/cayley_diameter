// Compiled covering with contexts: the windows of N = L + 1 letters over the language "every L-letter factor is in
// the list" (list = bad windows of L letters on closed walks, from the step before), the bad ones among them, and
// those that lie on a closed walk.  Same definition of a bad place as cover_ctx_b.py (tables from mk_seamtab.py).
// The triple rule is NOT applied (corrected grammar, SEAM_BLOCKS).
// usage: cover15 listL.txt L seamtab.txt seamfail.txt out.txt
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <omp.h>
typedef uint64_t u64;
static inline int LH(int l) { return l / 3 + 1; }
static inline int LG(int l) { return l % 3; }
static inline bool tight_next(int prev, int l) { return LG(prev) <= LH(l) && LH(l) <= LG(prev) + LH(prev); }
struct Seam { int K, id; };
int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: cover15 listL.txt L seamtab.txt seamfail.txt out.txt%c", 10); return 1; }
    const int L = atoi(argv[2]), N = L + 1;
    // the list, as codes in base 6 (first letter most significant), sorted
    std::vector<u64> V; { FILE *f = fopen(argv[1], "r"); if (!f) { fprintf(stderr, "no list%c", 10); return 1; } char b[128];
        while (fscanf(f, "%100s", b) == 1) { if ((int)strlen(b) != L) continue; u64 c = 0; for (int i = 0; i < L; i++) c = c * 6 + (b[i] - 48); V.push_back(c); } fclose(f); }
    std::sort(V.begin(), V.end()); V.erase(std::unique(V.begin(), V.end()), V.end());
    const size_t nv = V.size(); printf("list: %zu words of %d letters%c", nv, L, 10); fflush(stdout);
    u64 P6[32]; P6[0] = 1; for (int i = 1; i < 32; i++) P6[i] = P6[i - 1] * 6;
    // seams of the 10-letter windows
    std::unordered_map<u64, std::vector<Seam> > tab; { FILE *f = fopen(argv[3], "r"); if (!f) { fprintf(stderr, "no seamtab%c", 10); return 1; }
        static char line[1 << 16]; while (fgets(line, sizeof line, f)) { char *p = strtok(line, " \n"); if (!p || strlen(p) != 10) continue; u64 c = 0; for (int i = 0; i < 10; i++) c = c * 6 + (p[i] - 48);
            std::vector<Seam> &v = tab[c]; while (true) { char *a = strtok(0, " \n"); if (!a) break; char *b2 = strtok(0, " \n"); if (!b2) break; v.push_back(Seam{ atoi(a), atoi(b2) }); } } fclose(f); }
    std::vector<std::vector<std::string> > FL; { FILE *f = fopen(argv[4], "r"); if (!f) { fprintf(stderr, "no seamfail%c", 10); return 1; }
        size_t cap = 1 << 26; char *line = (char *)malloc(cap); while (fgets(line, (int)cap, f)) { size_t ln = strlen(line); if (ln + 1 >= cap) { fprintf(stderr, "line too long%c", 10); return 1; }
            char *p = strtok(line, " \n"); if (!p) continue; int id = atoi(p); if ((int)FL.size() <= id) FL.resize(id + 1);
            while (true) { char *a = strtok(0, " \n"); if (!a) break; if (a[0] == '=') continue; FL[id].push_back(a); } } fclose(f); free(line); }
    printf("windows with a usable seam: %zu, seams: %zu%c", tab.size(), FL.size(), 10); fflush(stdout);
    // edges: word i followed by letter l is a window when its last L letters are word j of the list
    const u64 TOPP = P6[L - 1];
    std::vector<std::vector<std::pair<unsigned, unsigned> > > part(omp_get_max_threads()); long long nwin = 0, nbad = 0;
    #pragma omp parallel
    { std::vector<std::pair<unsigned, unsigned> > &my = part[omp_get_thread_num()]; long long w1 = 0, b1 = 0; char s[40];
      #pragma omp for schedule(dynamic, 65536)
      for (long long i = 0; i < (long long)nv; i++) { u64 c = V[i]; int last = (int)(c % 6);
        for (int l = 0; l < 6; l++) { if (!tight_next(last, l)) continue; u64 c2 = (c % TOPP) * 6 + l;
            auto it = std::lower_bound(V.begin(), V.end(), c2); if (it == V.end() || *it != c2) continue;
            w1++;
            // the window: the letters of c, then l
            { u64 x = c; for (int k = L - 1; k >= 0; k--) { s[k] = (char)(48 + x % 6); x /= 6; } s[L] = (char)(48 + l); s[N] = 0; }
            u64 c10 = c / P6[L - 10]; bool bad = true; auto ts = tab.find(c10);
            if (ts != tab.end()) for (const Seam &sm : ts->second) { const char *cont = s + 2 + sm.K; int cl = N - 2 - sm.K; if (cl < 0) cl = 0; bool ok = true;
                for (const std::string &fc : FL[sm.id]) { int m = std::min(cl, (int)fc.size()); if (memcmp(cont, fc.data(), m) == 0) { ok = false; break; } }
                if (ok) { bad = false; break; } }
            if (bad) { b1++; my.push_back(std::make_pair((unsigned)i, (unsigned)(it - V.begin()))); } } }
      #pragma omp atomic
      nwin += w1;
      #pragma omp atomic
      nbad += b1; }
    printf("long windows (%d letters) in the language %lld, bad %lld%c", N, nwin, nbad, 10); fflush(stdout);
    std::vector<std::pair<unsigned, unsigned> > E; E.reserve((size_t)nbad); for (auto &p : part) { E.insert(E.end(), p.begin(), p.end()); std::vector<std::pair<unsigned, unsigned> >().swap(p); }
    // remove the vertices without a bad edge in or out, repeatedly
    std::vector<unsigned> outd(nv, 0), ind(nv, 0); for (auto &e : E) { outd[e.first]++; ind[e.second]++; }
    std::vector<u64> so(nv + 1, 0), si(nv + 1, 0); for (size_t i = 0; i < nv; i++) { so[i + 1] = so[i] + outd[i]; si[i + 1] = si[i] + ind[i]; }
    std::vector<unsigned> ao(E.size()), ai(E.size()); { std::vector<u64> po(so.begin(), so.end() - 1), pi(si.begin(), si.end() - 1); for (auto &e : E) { ao[po[e.first]++] = e.second; ai[pi[e.second]++] = e.first; } }
    std::vector<char> dead(nv, 0); std::vector<unsigned> st; for (size_t i = 0; i < nv; i++) if (!outd[i] || !ind[i]) { dead[i] = 1; st.push_back((unsigned)i); }
    while (!st.empty()) { unsigned v = st.back(); st.pop_back();
        for (u64 k = so[v]; k < so[v + 1]; k++) { unsigned u = ao[k]; if (!dead[u] && --ind[u] == 0) { dead[u] = 1; st.push_back(u); } }
        for (u64 k = si[v]; k < si[v + 1]; k++) { unsigned u = ai[k]; if (!dead[u] && --outd[u] == 0) { dead[u] = 1; st.push_back(u); } } }
    long long left = 0, states = 0; for (size_t i = 0; i < nv; i++) if (!dead[i]) states++;
    FILE *fo = fopen(argv[5], "w"); char s[40];
    for (auto &e : E) { if (dead[e.first] || dead[e.second]) continue; left++;
        u64 x = V[e.first]; for (int k = L - 1; k >= 0; k--) { s[k] = (char)(48 + x % 6); x /= 6; } s[L] = (char)(48 + V[e.second] % 6); s[N] = 10; fwrite(s, 1, N + 1, fo); }
    fclose(fo);
    printf("bad long windows that can lie on a closed walk: %lld (states %lld)%c", left, states, 10);
    return 0;
}
