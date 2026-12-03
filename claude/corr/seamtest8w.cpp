// seamtest7: seamtest6.cpp with the wide seams of width 5 (see mk_seamtest7.py).
// seamtest6: seamtest5.cpp for the line of width TT = 4 or 5 (environment SEG_T), see mk_seamtest6.py.
// seamtest5: seamtest4.cpp with two more rows in every closing part and with tests that launch a front from a
// deferred value (see mk_seamtest5.py).
// seamtest4: as seamtest3c.cpp for the functions of profauto7/profauto8 (see mk_seamtest4.py): states may have
// truncated rows, the test line contains the rows of the zone of the state only.
// seamtest3c: as seamtest3b.cpp, but the states of a function are tried in the order of their number of rows (the
// completely clean state first), which makes the tests that pass fast.
// seamtest3b: as seamtest3.cpp, but the test line ends with the left-movers that the last row still needs (no further
// token), and every kept function with at least one letter is tested (for a function that has all the letters of its
// word the line is then the whole line; for the others the rows beyond are complete and are not touched).
// seamtest3: closing tests for tight rings over any alphabet of letters (h; g), b = 1 mod 3 (the line of width 4).
//
// Input: the kept functions of the clean-state search (dump of profauto6 with PROF_TAGS=1 and PROF_MINDEP >= 5).
// A SEAM is given by g_a (number of left-movers between R_(q-1) and rho* = R_q), the letter (h_q; g_q) of rho*, the
// letters of R_(q+1), ..., R_(q+K) and the offset of lambda* (the left-mover number off + 1 after rho*).  The closing
// part and the explicit line are built as in seam_lib2.py (checked against the remainder by seam_check2.py).
// A seam is tested against every kept function with the tag that the seam needs and a first letter that may follow
// R_(q+K): is there a clean state of the function from which the line (closing part, rows of the function, the
// left-movers that the last row still needs, one more token) is sorted by M monotone moves with
// 3 M <= credit + 4 (K + 1)?  The search is exact (existence of the moves is certain; a failure may be due to the
// limits on states tried and nodes).
//
// usage: seamtest3 dumpfile outfile [alphabet mask=63] [maxK=6] [maxprofiles=200] [nodes=2000000] [stop at first failure=1]
// output lines: ga hq gq letters(digits) off K tag : tested passed failed undecided [first failing context]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <unordered_set>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <omp.h>
struct Solver {
    int m; std::unordered_map<std::string, int> failed; long long nodes, maxnodes; bool limit; std::vector<int> path;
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
                if (ok) { path.push_back(p * 2 + dir); return true; } if (limit) return false;
            }
        }
        failed[key] = rem;
        return false;
    }
    int solve(const int *rk, int mm, int tmax, long long mx) {
        m = mm; int a[64]; memcpy(a, rk, sizeof(int) * m); int inv = inversions(a, m);
        if (inv == 0) return 0;
        int t0 = (inv + 2) / 3; if ((t0 ^ inv) & 1) t0++;
        failed.clear(); nodes = 0; maxnodes = mx; limit = false; path.clear();
        for (int T = t0; T <= tmax; T += 2) { if (dfs(a, inv, T)) return T; if (limit) return -2; }
        return -1;
    }
};
struct Seam { int ga, hq, gq, off, K, tag, j, hl, wide = 0, cred = 0; std::vector<int> let; std::vector<int> kind, hh; std::vector<int> rpos; };
static const int GUARD = 2; static int TT = 4; static bool okplain = true, okwide = false; static int ANYTAG = 0, BONUS = 0, SGW = 0;      // kind 0 right-mover, 1 lambda*, 2 left-mover
// the closing part; returns false if the seam is not admissible with exactly these letters
static bool closing_region(Seam &s) {
    int j = 2 - s.ga; if (j < 0 || s.gq < j || s.off < j || TT - s.hq <= j) return false;
    if (s.wide && s.off <= j) return false;
    int needL = std::max(TT + 1, s.off + 3); int cum = s.gq; int K = -1;
    for (size_t m = 1; m <= s.let.size(); m++) { cum += s.let[m - 1] % 3; if (cum >= needL) { K = (int)m; break; } }
    if (K < 0 || K + GUARD != (int)s.let.size()) return false;
    K += GUARD; s.K = K; s.j = j; s.kind.clear(); s.hh.clear(); s.rpos.clear(); int num = 0; bool lam = false;
    if (s.wide) { s.kind.push_back(0); s.hh.push_back(TT - 1); }      // R_(q-1) with one cell left, no own left-mover
    for (int x = 0; x < s.gq; x++) { num++; if (num <= j) continue; if (num == s.off + 1) { s.kind.push_back(1); s.hh.push_back(0); lam = true; } else { s.kind.push_back(2); s.hh.push_back(0); } }
    int hl = 0, since = 0; int sg = s.gq;
    for (int m = 1; m <= K; m++) { int h = s.let[m - 1] / 3 + 1, g = s.let[m - 1] % 3; sg += g;
        if (lam && since < h) hl++;
        s.rpos.push_back((int)s.kind.size()); s.kind.push_back(0); s.hh.push_back(h);
        for (int x = 0; x < g; x++) { num++; if (num == s.off + 1) { s.kind.push_back(1); s.hh.push_back(0); lam = true; } else { s.kind.push_back(2); s.hh.push_back(0); if (lam) since++; } } }
    if (!lam) return false;
    s.hl = hl; s.tag = ((TT % 3 - sg - (s.wide ? s.ga : 0)) % 3 + 30) % 3; s.cred = TT * (K + 1) + (s.wide ? TT - 3 : 0) + BONUS + SGW * (sg - (K + 1) + (s.wide ? s.ga - 1 : 0));
    return true;
}
// explicit line for a seam and zone rows (code = steps to make, g, progress); returns the number of tokens or -1
static thread_local int WK[64], WD[64], WTOK[64];
static int build_line(const Seam &s, const int *rowc, const int *rowg, const int *rowp, int nrows, int *rk, int ovrow1 = -1, int ov1 = 0, int ovrow2 = -1, int ov2 = 0) {
    int kind[64], disp[64]; int N = 0;
    for (size_t i = 0; i < s.kind.size(); i++) { kind[N] = s.kind[i]; disp[N] = s.kind[i] == 0 ? TT - s.hh[i] : (s.kind[i] == 1 ? TT + s.hl : 0); N++; }
    if (ovrow1 >= 0) disp[s.rpos[ovrow1]] = ov1;
    if (ovrow2 >= 0) disp[s.rpos[ovrow2]] = ov2;
    int nclose = N; int rowstart[16];
    for (int x = 0; x < nrows; x++) { rowstart[x] = N; kind[N] = 0; disp[N] = rowc[x]; N++; for (int y = 0; y < rowg[x]; y++) { kind[N] = 2; disp[N] = 0; N++; } }
    // as many left-movers at the end as the right-typed tokens need
    int need = 0; for (int i = 0; i < N; i++) if (kind[i] != 2 && i + disp[i] + 1 > need) need = i + disp[i] + 1;
    while (N < need) { kind[N] = 2; disp[N] = 0; N++; }
    if (N > 48) return -1;
    int fin[64]; bool used[64]; for (int i = 0; i < N; i++) { fin[i] = -1; used[i] = false; }
    int lastfin = -1;
    for (int i = 0; i < N; i++) { if (kind[i] == 2) continue; int t = i + disp[i]; if (t >= N || used[t]) return -1; fin[i] = t; used[t] = true;
        if (kind[i] == 0) { if (t < lastfin) return -1; lastfin = t; } }      // right-movers keep their order
    int lefts[64], nl = 0; for (int i = 0; i < N; i++) if (kind[i] == 2) lefts[nl++] = i;
    int k4 = TT - s.j - 1; if (k4 - s.hq < 0 || k4 >= nl) return -1;
    int lf[64], c = 0;
    for (int i = 0; i < k4 - s.hq; i++) lf[c++] = lefts[i];
    lf[c++] = lefts[k4];
    for (int i = k4 - s.hq; i < k4; i++) lf[c++] = lefts[i];
    for (int i = k4 + 1; i < nl; i++) lf[c++] = lefts[i];
    { int x = 0; for (int t = 0; t < N; t++) if (!used[t]) fin[lf[x++]] = t; }
    int cur[64], n = 0; for (int i = 0; i < nclose; i++) cur[n++] = i;
    int rowL[64], nrl = 0; int before[16]; { int cnt = 0, ri = 0; for (int i = nclose; i < N; i++) { if (kind[i] == 0) before[ri++] = cnt; else { rowL[nrl++] = i; cnt++; } } }
    for (int cnt = 0; cnt <= nrl; cnt++) {
        for (int x = 0; x < nrows; x++) if (before[x] + rowp[x] == cnt) cur[n++] = rowstart[x];
        if (cnt < nrl) cur[n++] = rowL[cnt];
    }
    if (n != N) return -1;
    for (int i = 0; i < N; i++) { rk[i] = fin[cur[i]]; WK[i] = kind[cur[i]]; WD[i] = disp[cur[i]]; WTOK[i] = cur[i] < nclose ? 0 : 1; }
    return N;
}
struct Fn { int tag; std::string ctx; std::vector<std::pair<std::string, int> > prof; std::vector<std::vector<int> > vv, ww; };
int main(int argc, char **argv) {
    if (getenv("SEG_T")) TT = atoi(getenv("SEG_T"));
    if (getenv("SEAM_ANYTAG")) ANYTAG = atoi(getenv("SEAM_ANYTAG"));
    if (getenv("SEAM_BONUS")) BONUS = atoi(getenv("SEAM_BONUS"));
    if (getenv("SEAM_GW")) SGW = atoi(getenv("SEAM_GW"));
    if (argc < 3) { fprintf(stderr, "usage: seamtest3 dumpfile outfile [alphabet] [maxK] [maxprofiles] [nodes] [stopfirst]%c", 10); return 1; }
    int ALPHA = argc > 3 ? atoi(argv[3]) : 63, MAXK = argc > 4 ? atoi(argv[4]) : 6, MAXP = argc > 5 ? atoi(argv[5]) : 200; long long NODES = argc > 6 ? atoll(argv[6]) : 2000000LL; int STOP = argc > 7 ? atoi(argv[7]) : 1;
    std::vector<Fn> fns; { FILE *fi = fopen(argv[1], "r"); static char buf[1 << 22];
        while (fgets(buf, sizeof buf, fi)) { Fn f; char *tok = strtok(buf, " \n\r"); if (!tok) continue; f.tag = atoi(tok); tok = strtok(0, " \n\r"); f.ctx = tok; if (f.ctx == "-") f.ctx = ""; tok = strtok(0, " \n\r");
            while ((tok = strtok(0, " \n\r"))) { char *c = strchr(tok, ':');
                if (tok[0] == 'V') { f.vv.push_back({ tok[1] - 48, tok[2] - 48, tok[3] - 48, tok[4] - 48, atoi(c + 1) }); continue; }
                if (tok[0] == 'W') { f.ww.push_back({ tok[1] - 48, tok[2] - 48, tok[3] - 48, atoi(c + 1) }); continue; } std::string ps(tok, c - tok); if (ps.find((char)126) != std::string::npos) continue; if (ps == "=") ps = ""; f.prof.push_back(std::make_pair(ps, atoi(c + 1))); }
            { std::sort(f.prof.begin(), f.prof.end(), [](const std::pair<std::string, int> &x, const std::pair<std::string, int> &y) { if (x.first.size() != y.first.size()) return x.first.size() < y.first.size(); return x.second > y.second; }); fns.push_back(f); } }
        fclose(fi); }
    // seams
    std::vector<Seam> seams;
    auto inal = [&](int l) { return ((ALPHA >> l) & 1) != 0; };
    for (int ga = 0; ga <= 2; ga++) for (int lq = 0; lq < 6; lq++) { if (!inal(lq)) continue; int hq = lq / 3 + 1, gq = lq % 3;
        // some letter (ha; ga) of the alphabet with ga <= hq <= ga + ha
        okplain = false; okwide = false; for (int ha = 1; ha <= 2; ha++) if (inal((ha - 1) * 3 + ga) && ga <= hq && hq <= ga + ha) { if (TT - ha <= 3) okplain = true; else if (TT - ha == 4) okwide = true; }
        if (!okplain && !okwide) continue;
        std::vector<int> let;
        // depth first over the letters of R_(q+1), ...
        struct Rec { static void go(std::vector<int> &let, int ga, int hq, int gq, int ALPHA, int MAXK, std::vector<Seam> &out) {
            for (int wd = 0; wd <= 1; wd++) { if (wd == 0 && !okplain) continue; if (wd == 1 && !okwide) continue;
                for (int off = 0; off <= TT - 1; off++) { Seam s; s.ga = ga; s.hq = hq; s.gq = gq; s.off = off; s.let = let; s.wide = wd; if (!let.empty() && closing_region(s)) out.push_back(s); } }
            if ((int)let.size() >= MAXK + GUARD) return;
            int hp = let.empty() ? hq : let.back() / 3 + 1, gp = let.empty() ? gq : let.back() % 3;      // the row on the left of the new one
            for (int l = 0; l < 6; l++) { if (!((ALPHA >> l) & 1)) continue; int h = l / 3 + 1;
                if (!(gp <= h && h <= gp + hp)) continue;      // the row on the left has gp left-movers before this row
                // no three rows in one gap with equal needs
                if (!getenv("SEAM_BLOCKS") && let.size() >= 1) { int h2 = let.size() >= 2 ? let[let.size() - 2] / 3 + 1 : hq, g2 = let.size() >= 2 ? let[let.size() - 2] % 3 : gq; if (g2 == 0 && gp == 0 && h2 == hp && hp == h) continue; }
                let.push_back(l); go(let, ga, hq, gq, ALPHA, MAXK, out); let.pop_back(); }
        } };
        Rec::go(let, ga, hq, gq, ALPHA, MAXK, seams); }
    if (getenv("SEAM_FACTORS")) { std::vector<std::string> wins; FILE *ff = fopen(getenv("SEAM_FACTORS"), "r"); char fb[64]; while (ff && fscanf(ff, "%63s", fb) == 1) wins.push_back(fb); if (ff) fclose(ff);
        std::unordered_set<std::string> wk; for (const std::string &w : wins) { if (w.size() < 3) continue; int l0 = w[0] - 48; std::string k; k += (char)(48 + l0 % 3); k += (char)(48 + ((TT - (l0 / 3 + 1) > 3) ? 1 : 0)); k += w[1];
            for (size_t i = 2; i < w.size(); i++) { k += w[i]; wk.insert(k); } }
        std::vector<Seam> keep; for (const Seam &s : seams) { std::string k; k += (char)(48 + s.ga); k += (char)(48 + (s.wide != 0 ? 1 : 0)); k += (char)(48 + (s.hq - 1) * 3 + s.gq); for (size_t i = 0; i < s.let.size(); i++) k += (char)(48 + s.let[i]);
            if (wk.count(k)) keep.push_back(s); }
        seams.swap(keep); }
    if (getenv("SEAM_RHO") || getenv("SEAM_OFF")) { int rm = getenv("SEAM_RHO") ? atoi(getenv("SEAM_RHO")) : -1, om = getenv("SEAM_OFF") ? atoi(getenv("SEAM_OFF")) : -1;
        std::vector<Seam> keep; for (const Seam &sm : seams) { int dg = (sm.hq - 1) * 3 + sm.gq; if (((rm >> dg) & 1) && ((om >> sm.off) & 1)) keep.push_back(sm); } seams.swap(keep); }
    const bool BLOCKS_ON = getenv("SEAM_BLOCKS") != 0;
    FILE *WITF = getenv("SEAM_WITNESS") ? fopen(getenv("SEAM_WITNESS"), "w") : 0; const int WMAX = getenv("SEAM_WMAX") ? atoi(getenv("SEAM_WMAX")) : 3;
    const std::string WCTX = std::string(",") + (getenv("SEAM_WCTX") ? getenv("SEAM_WCTX") : "") + ",";
    if (getenv("SEAM_ONLY")) { std::string only = std::string(",") + getenv("SEAM_ONLY") + ","; std::vector<Seam> keep;
        for (const Seam &sm : seams) { std::string k = ","; for (int l : sm.let) k += (char)(48 + l); k += ","; if (only.find(k) != std::string::npos) keep.push_back(sm); } seams.swap(keep); }
    printf("functions: %zu, seams %zu, threads %d%c", fns.size(), seams.size(), omp_get_max_threads(), 10); fflush(stdout);
    std::vector<std::string> outline(seams.size()), failline(seams.size()); long long done = 0; const bool FAILL = getenv("SEAM_FAILLIST") != 0;
    #pragma omp parallel for schedule(dynamic, 1)
    for (long long si = 0; si < (long long)seams.size(); si++) {
        const Seam &s = seams[si]; int hK = s.let.back() / 3 + 1, gK = s.let.back() % 3; int hK1 = s.let.size() >= 2 ? s.let[s.let.size() - 2] / 3 + 1 : s.hq, gK1 = s.let.size() >= 2 ? s.let[s.let.size() - 2] % 3 : s.gq;
        int tested = 0, passed = 0, failed = 0, und = 0; std::string firstfail, faillist; Solver S; int wdone = 0;
        struct MV { int M = -1, lo = -1, undec = 1000000, N = 0; int rk[64]; bool built = false, noline = false; };
        std::unordered_map<std::string, MV> memo;
        auto ask = [&](MV &v, int tmax) -> int {      // least moves if at most tmax, -1 if not, -2 undecided
            if (v.noline) return -1; if (v.M >= 0) return v.M <= tmax ? v.M : -1; if (tmax <= v.lo) return -1; if (tmax >= v.undec) return -2;
            int r = S.solve(v.rk, v.N, tmax, NODES); if (r >= 0) { v.M = r; return r; } if (r == -1) { v.lo = tmax; return -1; } v.undec = tmax; return -2; };
        for (size_t fi = 0; fi < fns.size(); fi++) { const Fn &f = fns[fi]; if (!ANYTAG && f.tag != s.tag) continue;
            int d = (int)f.ctx.size(); int rowh[16], rowg[16], rowp[16]; for (int k = 0; k < d; k++) { int l = f.ctx[k] - 48; rowh[k] = l / 3 + 1; rowg[k] = l % 3; }
            // the first row of the function stands on the right of R_(q+K)
            if (d >= 1 && !(gK <= rowh[0] && rowh[0] <= gK + hK)) continue;
            if (!BLOCKS_ON && d >= 1 && gK1 == 0 && gK == 0 && hK1 == hK && hK == rowh[0]) continue;
            if (!BLOCKS_ON && d >= 2 && gK == 0 && rowg[0] == 0 && hK == rowh[0] && rowh[0] == rowh[1]) continue;
            tested++; int res = -1; bool undecided = false; int tried = 0;
            for (const auto &pv : f.prof) { if (tried++ >= MAXP) break; int r = (int)pv.first.size() / 2; if (r > d) continue; int rowc[16];
                for (int k = 0; k < r; k++) { rowp[k] = pv.first[2 * k] - 48; char t = pv.first[2 * k + 1]; rowc[k] = t == '-' ? TT - rowh[k] : t - 48; }
                std::string mk(f.ctx.begin(), f.ctx.begin() + r); mk += (char)124; mk += pv.first; MV &v = memo[mk];
                if (!v.built) { v.built = true; v.N = build_line(s, rowc, rowg, rowp, r, v.rk); if (v.N < 0) v.noline = true; }
                int M = ask(v, (pv.second + s.cred) / 3);
                if (M == -2) { undecided = true; continue; }
                if (M >= 0) { res = pv.second + s.cred - 3 * M;
                    if (WITF && (wdone < WMAX || WCTX.find(std::string(",") + (f.ctx.empty() ? "-" : f.ctx) + ",") != std::string::npos)) { wdone++;
                        int rk2[64]; int N2 = build_line(s, rowc, rowg, rowp, r, rk2); Solver S2; int M2 = S2.solve(rk2, N2, M, NODES);
                        int a2[64]; memcpy(a2, rk2, sizeof(int) * N2); std::string mv; bool mono = true;
                        for (int t = (int)S2.path.size() - 1; t >= 0; t--) { int p = S2.path[t] / 2, dir = S2.path[t] % 2; int before = Solver::inversions(a2, N2);
                            if (dir == 0) { int x = a2[p]; a2[p] = a2[p + 1]; a2[p + 1] = a2[p + 2]; a2[p + 2] = a2[p + 3]; a2[p + 3] = x; } else { int x = a2[p + 3]; a2[p + 3] = a2[p + 2]; a2[p + 2] = a2[p + 1]; a2[p + 1] = a2[p]; a2[p] = x; }
                            int after = Solver::inversions(a2, N2); if (after >= before) mono = false; char b[16]; snprintf(b, sizeof b, " %d%c", p, dir == 0 ? '>' : '<'); mv += b; }
                        bool sorted = Solver::inversions(a2, N2) == 0;
                        #pragma omp critical(wit)
                        { std::string ls; for (int l : s.let) ls += (char)(48 + l);
                          fprintf(WITF, "SEAM ga=%d hq=%d gq=%d letters=%s off=%d K=%d tag=%d wide=%d j=%d hl=%d seamcredit=%d%c", s.ga, s.hq, s.gq, ls.c_str(), s.off, s.K, s.tag, s.wide, s.j, s.hl, s.cred, 10);
                          fprintf(WITF, "FUNC context=%s tag=%d state=%s statecredit=%d rows=%d%c", f.ctx.empty() ? "-" : f.ctx.c_str(), f.tag, pv.first.c_str(), pv.second, r, 10);
                          fprintf(WITF, "LINE tokens=%d kinds=", N2); for (int i = 0; i < N2; i++) fputc(WK[i] == 0 ? 'R' : (WK[i] == 1 ? '*' : 'L'), WITF);
                          fprintf(WITF, " part="); for (int i = 0; i < N2; i++) fputc(WTOK[i] ? 'f' : 'c', WITF);
                          fprintf(WITF, " rank="); for (int i = 0; i < N2; i++) fprintf(WITF, "%s%d", i ? "," : "", rk2[i]);
                          fprintf(WITF, " inversions=%d%c", Solver::inversions(rk2, N2), 10);
                          fprintf(WITF, "ACCOUNT moves=%d (solver again: %d) cost=%d budget=%d rest=%d sorted=%s monotone=%s%c", M, M2, 3 * M, pv.second + s.cred, res, sorted ? "yes" : "NO", mono ? "yes" : "NO", 10);
                          fprintf(WITF, "MOVES%s%c%c", mv.c_str(), 10, 10); fflush(WITF); } }
                    break; } }
            if (res < 0) {      // (b): launch from the closing part
                int K = s.K; int lx = s.let[K - 2], ly = s.let[K - 1];
                for (const auto &v : f.vv) { if (v[0] != lx || v[1] != ly) continue; int a = v[2], b = v[3]; if (b > ly % 3 || a > lx % 3 + b || a > TT - (lx / 3 + 1) || b > TT - (ly / 3 + 1)) continue;
                    std::string mk; mk += (char)98; mk += (char)(48 + a); mk += (char)(48 + b); MV &mv = memo[mk];
                    if (!mv.built) { mv.built = true; mv.N = build_line(s, rowh, rowg, rowp, 0, mv.rk, K - 2, a, K - 1, b); if (mv.N < 0) mv.noline = true; }
                    int cred = v[4] + s.cred; if (cred < 0) continue; int M = ask(mv, cred / 3); if (M == -2) { undecided = true; continue; } if (M >= 0) { res = cred - 3 * M; break; } } }
            if (res < 0 && d >= 1) {      // (c): the newest row of the function is the row y of a pending value
                int K = s.K; int lx = s.let[K - 1]; int ly = f.ctx[0] - 48;
                for (const auto &v : f.ww) { if (v[0] != lx) continue; int a = v[1], b = v[2]; if (b > ly % 3 || a > lx % 3 + b || a > TT - (lx / 3 + 1) || b > TT - (ly / 3 + 1)) continue;
                    std::string mk; mk += (char)99; mk += (char)(48 + ly); mk += (char)(48 + a); mk += (char)(48 + b); MV &mv = memo[mk];
                    if (!mv.built) { mv.built = true; int rc[2] = { b, 0 }, rg[2] = { ly % 3, 0 }, rp[2] = { 0, 0 }; mv.N = build_line(s, rc, rg, rp, 1, mv.rk, K - 1, a); if (mv.N < 0) mv.noline = true; }
                    int cred = v[3] + s.cred; if (cred < 0) continue; int M = ask(mv, cred / 3); if (M == -2) { undecided = true; continue; } if (M >= 0) { res = cred - 3 * M; break; } } }
            if (res >= 0) passed++; else { if (undecided) und++; else failed++; if (firstfail.empty()) firstfail = f.ctx; if (FAILL) { if (!faillist.empty()) faillist += ' '; faillist += f.ctx.empty() ? std::string("-") : f.ctx; faillist += undecided ? '?' : '!'; } if (STOP) break; }
        }
        char head[256]; std::string ls; for (int l : s.let) ls += (char)(48 + l);
        snprintf(head, sizeof head, "%d %d %d %s %d %d %d %d : %d %d %d %d %s", s.ga, s.hq, s.gq, ls.c_str(), s.off, s.K, s.tag, s.wide, tested, passed, failed, und, firstfail.empty() ? "-" : firstfail.c_str());
        outline[si] = head; if (FAILL) { char hk[128]; snprintf(hk, sizeof hk, "%d %d %d %s %d %d %d %d :", s.ga, s.hq, s.gq, ls.c_str(), s.off, s.K, s.tag, s.wide); failline[si] = std::string(hk) + " " + (tested == 0 ? std::string("-?") : faillist); }
        #pragma omp critical
        { done++; if (done % 200 == 0) { printf("  %lld of %zu seams%c", done, seams.size(), 10); fflush(stdout); } }
    }
    FILE *fo = fopen(argv[2], "w"); int univ = 0, nofn = 0;
    if (FAILL) { FILE *ff2 = fopen(getenv("SEAM_FAILLIST"), "w"); for (size_t si = 0; si < seams.size(); si++) fprintf(ff2, "%s%c", failline[si].c_str(), 10); fclose(ff2); }
    for (size_t si = 0; si < seams.size(); si++) { fprintf(fo, "%s%c", outline[si].c_str(), 10); int t, p, f, u; sscanf(strchr(outline[si].c_str(), ':') + 1, "%d %d %d %d", &t, &p, &f, &u); if (t > 0 && f == 0 && u == 0) univ++; if (t == 0) nofn++; }
    fclose(fo);
    printf("seams %zu, universal (every function with the right tag passes) %d, without any function to test %d%c", seams.size(), univ, nofn, 10);
    return 0;
}
