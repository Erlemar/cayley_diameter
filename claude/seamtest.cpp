// seamtest: closing tests for rings with one left-mover in every gap (letters (1;1) and (2;1)), a = b = 1 mod 3.
//
// Input: the kept functions of the clean-state search (dump of profauto5 with PROF_TAGS=1 and PROF_MINDEP=5).
// A closing part is given by the needs of R_(q+1..q+4), the offset of lambda* (1 or 2) and the need of rho*.
// For every closing part and every function with tag 2 and at least five letters: is there a clean state of the
// function from which the explicit line (closing part, the rows of the function, three more left-movers) is sorted by
// M monotone moves with 3 M <= credit + 20?  The line is built as in seam_lib.py (checked against the remainder).
//
// usage: seamtest dumpfile outfile [maxprofiles=200] [nodes=3000000]
// output lines:  h1h2h3h4 offset hrho context result   (result: slack >= 0 when passed, -1 failed, -2 undecided)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <omp.h>
struct Solver {
    int m; std::unordered_map<std::string, int> failed; long long nodes, maxnodes; bool limit;
    static int inversions(const int *a, int m) { int inv = 0; for (int i = 0; i < m; i++) for (int j = i + 1; j < m; j++) if (a[i] > a[j]) inv++; return inv; }
    bool dfs(int *a, int inv, int rem) {
        if (inv == 0) return true;
        int need = (inv + 2) / 3; if ((need ^ inv) & 1) need++;
        if (need > rem) return false;
        if (++nodes > maxnodes) { limit = true; return false; }
        std::string key((const char *)0, 0); key.resize(m); for (int i = 0; i < m; i++) key[i] = (char)a[i];
        auto it = failed.find(key); if (it != failed.end() && it->second >= rem) return false;
        for (int pass = 0; pass < 2; pass++) {
            int want = pass == 0 ? -3 : -1;
            if (pass == 1 && (inv - 1 + 2) / 3 > rem - 1) break;
            for (int p = 0; p + 3 < m; p++) for (int dir = 0; dir < 2; dir++) {
                int dl = 0;
                if (dir == 0) { for (int i = 1; i <= 3; i++) dl += (a[p + i] < a[p]) ? -1 : 1; } else { for (int i = 0; i <= 2; i++) dl += (a[p + i] > a[p + 3]) ? -1 : 1; }
                if (dl != want) continue;
                if (dir == 0) { int x = a[p]; a[p] = a[p + 1]; a[p + 1] = a[p + 2]; a[p + 2] = a[p + 3]; a[p + 3] = x; } else { int x = a[p + 3]; a[p + 3] = a[p + 2]; a[p + 2] = a[p + 1]; a[p + 1] = a[p]; a[p] = x; }
                bool ok = dfs(a, inv + dl, rem - 1);
                if (dir == 0) { int x = a[p + 3]; a[p + 3] = a[p + 2]; a[p + 2] = a[p + 1]; a[p + 1] = a[p]; a[p] = x; } else { int x = a[p]; a[p] = a[p + 1]; a[p + 1] = a[p + 2]; a[p + 2] = a[p + 3]; a[p + 3] = x; }
                if (ok) return true; if (limit) return false;
            }
        }
        failed[key] = rem;
        return false;
    }
    // least number of moves up to tmax; -1 none, -2 node limit
    int solve(const int *rk, int mm, int tmax, long long mx) {
        m = mm; int a[48]; memcpy(a, rk, sizeof(int) * m); int inv = inversions(a, m);
        if (inv == 0) return 0;
        int t0 = (inv + 2) / 3; if ((t0 ^ inv) & 1) t0++;
        failed.clear(); nodes = 0; maxnodes = mx; limit = false;
        for (int T = t0; T <= tmax; T += 2) { if (dfs(a, inv, T)) return T; if (limit) return -2; }
        return -1;
    }
};
// explicit line: returns the number of tokens, rk = target index of the token at each place of the current arrangement
static int build_line(const int *hc, int off, int hrho, const int *rowh, const int *rowp, int nrows, int *rk) {
    int kind[48], hh[48]; int N = 0;      // kind 0 right-mover, 1 lambda*, 2 left-mover
    int hl;
    if (off == 1) { kind[N] = 0; hh[N++] = hc[0]; kind[N++] = 1; kind[N] = 0; hh[N++] = hc[1]; kind[N++] = 2; kind[N] = 0; hh[N++] = hc[2]; kind[N++] = 2; kind[N] = 0; hh[N++] = hc[3]; kind[N++] = 2; hl = 1 + (hc[2] == 2 ? 1 : 0); }
    else { kind[N] = 0; hh[N++] = hc[0]; kind[N++] = 2; kind[N] = 0; hh[N++] = hc[1]; kind[N++] = 1; kind[N] = 0; hh[N++] = hc[2]; kind[N++] = 2; kind[N] = 0; hh[N++] = hc[3]; kind[N++] = 2; hl = 1 + (hc[3] == 2 ? 1 : 0); }
    int nclose = N;
    for (int j = 0; j < nrows; j++) { kind[N] = 0; hh[N++] = rowh[j]; kind[N++] = 2; }
    for (int x = 0; x < 3; x++) kind[N++] = 2;
    int fin[48]; bool used[48]; for (int i = 0; i < N; i++) { fin[i] = -1; used[i] = false; }
    for (int i = 0; i < N; i++) { int t; if (kind[i] == 0) t = i + 4 - hh[i]; else if (kind[i] == 1) t = i + 4 + hl; else continue; if (t >= N || used[t]) return -1; fin[i] = t; used[t] = true; }
    int lefts[48], nl = 0; for (int i = 0; i < N; i++) if (kind[i] == 2) lefts[nl++] = i;
    int lf[48], c = 0; int k4 = 2;
    for (int i = 0; i < k4 - hrho; i++) lf[c++] = lefts[i];
    lf[c++] = lefts[k4];
    for (int i = k4 - hrho; i < k4; i++) lf[c++] = lefts[i];
    for (int i = k4 + 1; i < nl; i++) lf[c++] = lefts[i];
    { int x = 0; for (int t = 0; t < N; t++) if (!used[t]) fin[lf[x++]] = t; }
    // current arrangement
    int cur[48], n = 0; for (int i = 0; i < nclose; i++) cur[n++] = i;
    int nrl = nrows + 3;
    for (int cnt = 0; cnt <= nrl; cnt++) {
        for (int j = 0; j < nrows; j++) if (j + rowp[j] == cnt) cur[n++] = nclose + 2 * j;
        if (cnt < nrl) cur[n++] = (cnt < nrows) ? nclose + 2 * cnt + 1 : nclose + 2 * nrows + (cnt - nrows);
    }
    for (int i = 0; i < N; i++) rk[i] = fin[cur[i]];
    return N;
}
struct Fn { int tag; std::string ctx; std::vector<std::pair<std::string, int> > prof; };
int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: seamtest dumpfile outfile [maxprofiles] [nodes]%c", 10); return 1; }
    int MAXP = argc > 3 ? atoi(argv[3]) : 200; long long NODES = argc > 4 ? atoll(argv[4]) : 3000000LL;
    std::vector<Fn> fns; { FILE *fi = fopen(argv[1], "r"); static char buf[1 << 20];
        while (fgets(buf, sizeof buf, fi)) { Fn f; char *tok = strtok(buf, " \n\r"); if (!tok) continue; f.tag = atoi(tok); tok = strtok(0, " \n\r"); f.ctx = tok; if (f.ctx == "-") f.ctx = ""; tok = strtok(0, " \n\r");
            while ((tok = strtok(0, " \n\r"))) { char *c = strchr(tok, ':'); std::string ps(tok, c - tok); if (ps == "-") ps = ""; f.prof.push_back(std::make_pair(ps, atoi(c + 1))); }
            if (f.tag == 2 && f.ctx.size() >= 5) { std::sort(f.prof.begin(), f.prof.end(), [](const std::pair<std::string, int> &x, const std::pair<std::string, int> &y) { if (x.second != y.second) return x.second > y.second; return x.first.size() < y.first.size(); }); fns.push_back(f); } }
        fclose(fi); }
    printf("functions with tag 2 and at least five letters: %zu, threads %d%c", fns.size(), omp_get_max_threads(), 10); fflush(stdout);
    int NC = 64; std::vector<int> result((size_t)NC * fns.size(), -9);
    long long done = 0;
    #pragma omp parallel for schedule(dynamic, 1) collapse(2)
    for (int cc = 0; cc < NC; cc++) for (long long fi = 0; fi < (long long)fns.size(); fi++) {
        int hc[4]; for (int i = 0; i < 4; i++) hc[i] = 1 + ((cc >> i) & 1); int off = 1 + ((cc >> 4) & 1), hrho = 1 + ((cc >> 5) & 1);
        const Fn &f = fns[fi]; int d = (int)f.ctx.size(); int rowh[16], rowp[16]; for (int k = 0; k < d; k++) rowh[k] = f.ctx[k] == '1' ? 1 : 2;
        Solver S; int res = -1; int tried = 0; bool undecided = false;
        for (const auto &pv : f.prof) { if (tried++ >= MAXP) break; int r = (int)pv.first.size(); for (int k = 0; k < d; k++) rowp[k] = k < r ? pv.first[k] - 48 : 4 - rowh[k];
            int rk[48]; int N = build_line(hc, off, hrho, rowh, rowp, d, rk); if (N < 0) continue;
            int tmax = (pv.second + 20) / 3; int M = S.solve(rk, N, tmax, NODES);
            if (M == -2) { undecided = true; continue; }
            if (M >= 0) { res = pv.second + 20 - 3 * M; break; } }
        if (res < 0 && undecided) res = -2;
        result[(size_t)cc * fns.size() + fi] = res;
        #pragma omp critical
        { done++; if (done % 2000 == 0) { printf("  %lld of %lld tests%c", done, (long long)NC * (long long)fns.size(), 10); fflush(stdout); } }
    }
    FILE *fo = fopen(argv[2], "w");
    for (int cc = 0; cc < NC; cc++) { int pass = 0, fail = 0, und = 0;
        for (size_t fi = 0; fi < fns.size(); fi++) { int r = result[(size_t)cc * fns.size() + fi]; if (r >= 0) pass++; else if (r == -2) und++; else fail++;
            fprintf(fo, "%d%d%d%d %d %d %s %d%c", 1 + (cc & 1), 1 + ((cc >> 1) & 1), 1 + ((cc >> 2) & 1), 1 + ((cc >> 3) & 1), 1 + ((cc >> 4) & 1), 1 + ((cc >> 5) & 1), fns[fi].ctx.c_str(), r, 10); }
        printf("closing needs %d%d%d%d offset %d need of rho* %d: passed %d, failed %d, undecided %d%c", 1 + (cc & 1), 1 + ((cc >> 1) & 1), 1 + ((cc >> 2) & 1), 1 + ((cc >> 3) & 1), 1 + ((cc >> 4) & 1), 1 + ((cc >> 5) & 1), pass, fail, und, 10); }
    fclose(fo);
    return 0;
}
