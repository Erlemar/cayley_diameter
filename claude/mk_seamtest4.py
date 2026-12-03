"""Builds seamtest4.cpp from seamtest3c.cpp: closing tests for the functions of profauto7/profauto8 (states with
truncated rows).  A state lists, for every row of its zone, the progress and either "-" or the number of steps to
which the row is truncated.  The test line consists of the closing part, the rows of the ZONE of the state (not of
further rows of the context) and as many left-movers as the right-typed tokens still need; a truncated row only has
to make its truncated number of steps.  Right-movers other than lambda* must keep their order (otherwise the state
does not count).  Only the standard states of a function are used, not its deferred values."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "seamtest3c.cpp", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)


rep("// seamtest3c: as seamtest3b.cpp,", "// seamtest4: as seamtest3c.cpp for the functions of profauto7/profauto8 (see mk_seamtest4.py): states may have\n// truncated rows, the test line contains the rows of the zone of the state only.\n// seamtest3c: as seamtest3b.cpp,")
# the line builder: rows with codes instead of needs, padding, order check
i0 = s.index("// explicit line for a seam and rows (h, g, progress); returns the number of tokens or -1")
i1 = s.index("struct Fn {")
builder = """// explicit line for a seam and zone rows (code = steps to make, g, progress); returns the number of tokens or -1
static int build_line(const Seam &s, const int *rowc, const int *rowg, const int *rowp, int nrows, int *rk) {
    int kind[64], disp[64]; int N = 0;
    for (size_t i = 0; i < s.kind.size(); i++) { kind[N] = s.kind[i]; disp[N] = s.kind[i] == 0 ? 4 - s.hh[i] : (s.kind[i] == 1 ? 4 + s.hl : 0); N++; }
    int nclose = N; int rowstart[16];
    for (int x = 0; x < nrows; x++) { rowstart[x] = N; kind[N] = 0; disp[N] = rowc[x]; N++; for (int y = 0; y < rowg[x]; y++) { kind[N] = 2; disp[N] = 0; N++; } }
    // as many left-movers at the end as the right-typed tokens need
    int need = 0; for (int i = 0; i < N; i++) if (kind[i] != 2 && i + disp[i] + 1 > need) need = i + disp[i] + 1;
    while (N < need) { kind[N] = 2; disp[N] = 0; N++; }
    if (N > 40) return -1;
    int fin[64]; bool used[64]; for (int i = 0; i < N; i++) { fin[i] = -1; used[i] = false; }
    int lastfin = -1;
    for (int i = 0; i < N; i++) { if (kind[i] == 2) continue; int t = i + disp[i]; if (t >= N || used[t]) return -1; fin[i] = t; used[t] = true;
        if (kind[i] == 0) { if (t < lastfin) return -1; lastfin = t; } }      // right-movers keep their order
    int lefts[64], nl = 0; for (int i = 0; i < N; i++) if (kind[i] == 2) lefts[nl++] = i;
    int k4 = 4 - s.j - 1; if (k4 - s.hq < 0 || k4 >= nl) return -1;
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
    for (int i = 0; i < N; i++) rk[i] = fin[cur[i]];
    return N;
}
"""
s = s[:i0] + builder + s[i1:]
# parsing of the states: two characters for each row; "=" is the state without rows
rep("std::string ps(tok, c - tok); if (ps == \"-\") ps = \"\"; f.prof.push_back(std::make_pair(ps, atoi(c + 1))); }",
    "std::string ps(tok, c - tok); if (ps == \"=\") ps = \"\"; f.prof.push_back(std::make_pair(ps, atoi(c + 1))); }")
# the test loop: rows of the zone only
old = ("            for (const auto &pv : f.prof) { if (tried++ >= MAXP) break; int r = (int)pv.first.size(); for (int k = 0; k < d; k++) rowp[k] = k < r ? pv.first[k] - 48 : 4 - rowh[k];\n"
       "                int rk[64]; int N = build_line(s, rowh, rowg, rowp, d, rk); if (N < 0) continue;")
new = ("            for (const auto &pv : f.prof) { if (tried++ >= MAXP) break; int r = (int)pv.first.size() / 2; if (r > d) continue; int rowc[16];\n"
       "                for (int k = 0; k < r; k++) { rowp[k] = pv.first[2 * k] - 48; char t = pv.first[2 * k + 1]; rowc[k] = t == '-' ? 4 - rowh[k] : t - 48; }\n"
       "                int rk[64]; int N = build_line(s, rowc, rowg, rowp, r, rk); if (N < 0) continue;")
rep(old, new)
open(W + "seamtest4.cpp", "w", encoding="utf-8").write(s)
print("written seamtest4.cpp")
