// seamtest2: closing tests for rings with one left-mover in every gap (letters (1;1) and (2;1)), a = b = 1 mod 3,
// by a search over clean arrangements with gadgets (instead of one deep search for each state as in seamtest.cpp).
//
// Input: the kept functions of the clean-state search (dump of profauto5 with PROF_TAGS=1 and PROF_MINDEP=5).
// A closing part is given by the needs of R_(q+1..q+4), the offset of lambda* (1 or 2) and the need of rho*.
// For a closing part and a function with tag 2: the explicit line is the closing part, the rows of the function and
// three more left-movers (built as in seam_lib.py).  An arrangement is CLEAN when each of its inversions is an
// inversion of the fresh line (so nothing has been crossed that must not be crossed).  The states of the function are
// clean arrangements with credit (credit of the state + 20 for the five right-typed tokens of the closing part).
// From a clean arrangement a GADGET (at most GMAX monotone moves through unclean arrangements) leads to another one
// and costs 3 for each move.  The function passes when the sorted line is reached with credit >= 0.
//
// usage: seamtest2 dumpfile outfile [GMAX=10] [maxnodes for one test=30000000] [conn=0]
// output lines:  h1h2h3h4 offset hrho context result   (result: best credit at the sorted line, -1 failed, -2 undecided)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <omp.h>
typedef unsigned long long u64;
struct A2 { u64 a, b; bool operator==(const A2 &o) const { return a == o.a && b == o.b; } };
struct A2H { size_t operator()(const A2 &k) const { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; return (size_t)x; } };
static inline A2 packarr(const int *a, int m) { A2 k; k.a = 0; k.b = 0; for (int i = 0; i < m; i++) { if (i < 12) k.a |= (u64)a[i] << (5 * i); else k.b |= (u64)a[i] << (5 * (i - 12)); } return k; }
static inline void unpackarr(const A2 &k, int *a, int m) { for (int i = 0; i < m; i++) a[i] = (int)(((i < 12) ? (k.a >> (5 * i)) : (k.b >> (5 * (i - 12)))) & 31); }
static int GMAX = 10, CONN = 0;
// explicit line: fin = target index of the token at each place of the FRESH line; cur = places of the fresh line in the current order
static int build_line(const int *hc, int off, int hrho, const int *rowh, const int *rowp, int nrows, int *fin, int *cur) {
    int kind[48], hh[48]; int N = 0; int hl;
    if (off == 1) { kind[N] = 0; hh[N++] = hc[0]; kind[N++] = 1; kind[N] = 0; hh[N++] = hc[1]; kind[N++] = 2; kind[N] = 0; hh[N++] = hc[2]; kind[N++] = 2; kind[N] = 0; hh[N++] = hc[3]; kind[N++] = 2; hl = 1 + (hc[2] == 2 ? 1 : 0); }
    else { kind[N] = 0; hh[N++] = hc[0]; kind[N++] = 2; kind[N] = 0; hh[N++] = hc[1]; kind[N++] = 1; kind[N] = 0; hh[N++] = hc[2]; kind[N++] = 2; kind[N] = 0; hh[N++] = hc[3]; kind[N++] = 2; hl = 1 + (hc[3] == 2 ? 1 : 0); }
    int nclose = N;
    for (int j = 0; j < nrows; j++) { kind[N] = 0; hh[N++] = rowh[j]; kind[N++] = 2; }
    for (int x = 0; x < 3; x++) kind[N++] = 2;
    if (N > 24) return -1;
    bool used[48]; for (int i = 0; i < N; i++) { fin[i] = -1; used[i] = false; }
    for (int i = 0; i < N; i++) { int t; if (kind[i] == 0) t = i + 4 - hh[i]; else if (kind[i] == 1) t = i + 4 + hl; else continue; if (t >= N || used[t]) return -1; fin[i] = t; used[t] = true; }
    int lefts[48], nl = 0; for (int i = 0; i < N; i++) if (kind[i] == 2) lefts[nl++] = i;
    int lf[48], c = 0; int k4 = 2;
    for (int i = 0; i < k4 - hrho; i++) lf[c++] = lefts[i];
    lf[c++] = lefts[k4];
    for (int i = k4 - hrho; i < k4; i++) lf[c++] = lefts[i];
    for (int i = k4 + 1; i < nl; i++) lf[c++] = lefts[i];
    { int x = 0; for (int t = 0; t < N; t++) if (!used[t]) fin[lf[x++]] = t; }
    int n = 0; for (int i = 0; i < nclose; i++) cur[n++] = i;
    int nrl = nrows + 3;
    for (int cnt = 0; cnt <= nrl; cnt++) {
        for (int j = 0; j < nrows; j++) if (j + rowp[j] == cnt) cur[n++] = nclose + 2 * j;
        if (cnt < nrl) cur[n++] = (cnt < nrows) ? nclose + 2 * cnt + 1 : nclose + 2 * nrows + (cnt - nrows);
    }
    return N;
}
struct Fn { int tag; std::string ctx; std::vector<std::pair<std::string, int> > prof; };
// one test: best credit at the sorted line, -1 if it cannot be reached, -2 if the node limit was hit
static int run_test(const int *hc, int off, int hrho, const Fn &f, long long maxnodes) {
    int d = (int)f.ctx.size(); int rowh[16], rowp[16]; for (int k = 0; k < d; k++) rowh[k] = f.ctx[k] == '1' ? 1 : 2;
    int fin[48], cur[48]; for (int k = 0; k < d; k++) rowp[k] = 0;
    int N = build_line(hc, off, hrho, rowh, rowp, d, fin, cur); if (N < 0) return -1;
    // inversions of the fresh line, by target ranks
    static thread_local bool inv0[32][32]; for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) inv0[i][j] = false;
    for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) if (fin[i] > fin[j]) inv0[fin[i]][fin[j]] = true;
    auto clean = [&](const int *a) { for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) if (a[i] > a[j] && !inv0[a[i]][a[j]]) return false; return true; };
    auto sorted = [&](const int *a) { for (int i = 0; i + 1 < N; i++) if (a[i] > a[i + 1]) return false; return true; };
    const int CMAXC = 64; std::unordered_map<A2, int, A2H> best; std::vector<std::vector<A2> > bucket(CMAXC + 1);
    for (const auto &pv : f.prof) { int r = (int)pv.first.size(); for (int k = 0; k < d; k++) rowp[k] = k < r ? pv.first[k] - 48 : 4 - rowh[k];
        int fin2[48], cur2[48]; if (build_line(hc, off, hrho, rowh, rowp, d, fin2, cur2) < 0) continue;
        int a[48]; for (int i = 0; i < N; i++) a[i] = fin[cur2[i]];
        int v = std::min(pv.second + 20, CMAXC); A2 k = packarr(a, N); auto it = best.find(k); if (it == best.end() || it->second < v) { best[k] = v; bucket[v].push_back(k); } }
    long long nodes = 0; int answer = -1;
    for (int v = CMAXC; v >= 0; v--) for (size_t t = 0; t < bucket[v].size(); t++) { A2 k0 = bucket[v][t]; auto it0 = best.find(k0); if (it0 == best.end() || it0->second != v) continue;
        int a0[48]; unpackarr(k0, a0, N);
        if (sorted(a0)) { if (v > answer) answer = v; return answer; }
        if (v < 3) continue;
        // gadgets from a0
        std::unordered_map<A2, int, A2H> seen; seen[k0] = 0;
        std::vector<std::vector<int> > layer, next; { std::vector<int> st(a0, a0 + N); st.push_back(100); st.push_back(-100); layer.push_back(st); }
        int maxd = std::min(GMAX, v / 3);
        for (int dd = 1; dd <= maxd && !layer.empty(); dd++) { next.clear();
            for (size_t x = 0; x < layer.size(); x++) { int a[48]; memcpy(a, layer[x].data(), sizeof(int) * N); int slo = layer[x][N], shi = layer[x][N + 1];
                for (int q = 0; q + 3 < N; q++) for (int dir = 0; dir < 2; dir++) {
                    if (CONN >= 0 && shi >= slo && (q > shi + CONN || q + 3 < slo - CONN)) continue;
                    int dl = 0;
                    if (dir == 0) { for (int i = 1; i <= 3; i++) dl += (a[q + i] < a[q]) ? -1 : 1; } else { for (int i = 0; i <= 2; i++) dl += (a[q + i] > a[q + 3]) ? -1 : 1; }
                    if (dl != -3 && dl != -1) continue;
                    int b[48]; memcpy(b, a, sizeof(int) * N);
                    if (dir == 0) { int y = b[q]; b[q] = b[q + 1]; b[q + 1] = b[q + 2]; b[q + 2] = b[q + 3]; b[q + 3] = y; } else { int y = b[q + 3]; b[q + 3] = b[q + 2]; b[q + 2] = b[q + 1]; b[q + 1] = b[q]; b[q] = y; }
                    A2 kk = packarr(b, N); if (seen.count(kk)) continue; seen[kk] = dd; nodes++;
                    if (clean(b)) { int nv = v - 3 * dd; auto it = best.find(kk); if (it == best.end() || it->second < nv) { best[kk] = nv; bucket[nv].push_back(kk); } }
                    else if (dd < maxd) { std::vector<int> st(b, b + N); st.push_back(std::min(slo, q)); st.push_back(std::max(shi, q + 3)); next.push_back(st); }
                } }
            layer.swap(next); }
        if (nodes > maxnodes) return -2;
    }
    return answer;
}
int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: seamtest2 dumpfile outfile [GMAX] [maxnodes] [conn]%c", 10); return 1; }
    if (argc > 3) GMAX = atoi(argv[3]); long long NODES = argc > 4 ? atoll(argv[4]) : 30000000LL; if (argc > 5) CONN = atoi(argv[5]);
    std::vector<Fn> fns; { FILE *fi = fopen(argv[1], "r"); static char buf[1 << 20];
        while (fgets(buf, sizeof buf, fi)) { Fn f; char *tok = strtok(buf, " \n\r"); if (!tok) continue; f.tag = atoi(tok); tok = strtok(0, " \n\r"); f.ctx = tok; if (f.ctx == "-") f.ctx = ""; tok = strtok(0, " \n\r");
            while ((tok = strtok(0, " \n\r"))) { char *c = strchr(tok, ':'); std::string ps(tok, c - tok); if (ps == "-") ps = ""; f.prof.push_back(std::make_pair(ps, atoi(c + 1))); }
            if (f.tag == 2 && f.ctx.size() >= 5) fns.push_back(f); }
        fclose(fi); }
    printf("functions with tag 2 and at least five letters: %zu, gadgets of at most %d moves, threads %d%c", fns.size(), GMAX, omp_get_max_threads(), 10); fflush(stdout);
    int NC = 64; std::vector<int> result((size_t)NC * fns.size(), -9); long long done = 0;
    #pragma omp parallel for schedule(dynamic, 1) collapse(2)
    for (int cc = 0; cc < NC; cc++) for (long long fi = 0; fi < (long long)fns.size(); fi++) {
        int hc[4]; for (int i = 0; i < 4; i++) hc[i] = 1 + ((cc >> i) & 1); int off = 1 + ((cc >> 4) & 1), hrho = 1 + ((cc >> 5) & 1);
        int res = run_test(hc, off, hrho, fns[fi], NODES);
        result[(size_t)cc * fns.size() + fi] = res;
        #pragma omp critical
        { done++; if (done % 1000 == 0) { printf("  %lld of %lld tests%c", done, (long long)NC * (long long)fns.size(), 10); fflush(stdout); } }
    }
    FILE *fo = fopen(argv[2], "w");
    for (int cc = 0; cc < NC; cc++) { int pass = 0, fail = 0, und = 0;
        for (size_t fi = 0; fi < fns.size(); fi++) { int r = result[(size_t)cc * fns.size() + fi]; if (r >= 0) pass++; else if (r == -2) und++; else fail++;
            fprintf(fo, "%d%d%d%d %d %d %s %d%c", 1 + (cc & 1), 1 + ((cc >> 1) & 1), 1 + ((cc >> 2) & 1), 1 + ((cc >> 3) & 1), 1 + ((cc >> 4) & 1), 1 + ((cc >> 5) & 1), fns[fi].ctx.c_str(), r, 10); }
        printf("closing needs %d%d%d%d offset %d need of rho* %d: passed %d, failed %d, undecided %d%c", 1 + (cc & 1), 1 + ((cc >> 1) & 1), 1 + ((cc >> 2) & 1), 1 + ((cc >> 3) & 1), 1 + ((cc >> 4) & 1), 1 + ((cc >> 5) & 1), pass, fail, und, 10); }
    fclose(fo);
    return 0;
}
