# seamtest8w.cpp = seamtest8c.cpp with a witness printer (asked by Codex, 2026-11-28).
# SEAM_WITNESS=file : for every seam that is tested (use SEAM_ONLY to select), write the exact line and the move
#                     sequence found by the solver for the first SEAM_WMAX (default 3) passing functions and for every
#                     passing function whose context is in SEAM_WCTX (comma-separated contexts, "-" = empty context).
# Only tests of kind (a) are printed: a standard state of the function, the line = closing part + rows of the state.
# A move "p>" takes the token at position p to position p + 3 (the three tokens between shift one place left);
# a move "p<" takes the token at position p + 3 to position p.  Positions count from 0.  rank = final place.
import os
D = os.path.dirname(os.path.abspath(__file__))
s = open(os.path.join(D, "seamtest8c.cpp"), encoding="utf-8").read()
def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a)
    s = s.replace(a, b)
# the solver records the moves
rep("    int m; std::unordered_map<std::string, int> failed; long long nodes, maxnodes; bool limit;",
    "    int m; std::unordered_map<std::string, int> failed; long long nodes, maxnodes; bool limit; std::vector<int> path;")
rep("                if (ok) return true; if (limit) return false;",
    "                if (ok) { path.push_back(p * 2 + dir); return true; } if (limit) return false;")
rep("        failed.clear(); nodes = 0; maxnodes = mx; limit = false;",
    "        failed.clear(); nodes = 0; maxnodes = mx; limit = false; path.clear();")
# build_line remembers kinds and displacements in the order of the line
rep("static int build_line(const Seam &s,", "static thread_local int WK[64], WD[64], WTOK[64];\nstatic int build_line(const Seam &s,")
rep("    for (int i = 0; i < N; i++) rk[i] = fin[cur[i]];\n    return N;",
    "    for (int i = 0; i < N; i++) { rk[i] = fin[cur[i]]; WK[i] = kind[cur[i]]; WD[i] = disp[cur[i]]; WTOK[i] = cur[i] < nclose ? 0 : 1; }\n    return N;")
# the witness branch, kind (a)
rep("                if (M >= 0) { res = pv.second + s.cred - 3 * M; break; } }\n            if (res < 0) {      // (b): launch from the closing part",
    "                if (M >= 0) { res = pv.second + s.cred - 3 * M;\n"
    "                    if (WITF && (wdone < WMAX || WCTX.find(std::string(\",\") + (f.ctx.empty() ? \"-\" : f.ctx) + \",\") != std::string::npos)) { wdone++;\n"
    "                        int rk2[64]; int N2 = build_line(s, rowc, rowg, rowp, r, rk2); Solver S2; int M2 = S2.solve(rk2, N2, M, NODES);\n"
    "                        int a2[64]; memcpy(a2, rk2, sizeof(int) * N2); std::string mv; bool mono = true;\n"
    "                        for (int t = (int)S2.path.size() - 1; t >= 0; t--) { int p = S2.path[t] / 2, dir = S2.path[t] % 2; int before = Solver::inversions(a2, N2);\n"
    "                            if (dir == 0) { int x = a2[p]; a2[p] = a2[p + 1]; a2[p + 1] = a2[p + 2]; a2[p + 2] = a2[p + 3]; a2[p + 3] = x; } else { int x = a2[p + 3]; a2[p + 3] = a2[p + 2]; a2[p + 2] = a2[p + 1]; a2[p + 1] = a2[p]; a2[p] = x; }\n"
    "                            int after = Solver::inversions(a2, N2); if (after >= before) mono = false; char b[16]; snprintf(b, sizeof b, \" %d%c\", p, dir == 0 ? '>' : '<'); mv += b; }\n"
    "                        bool sorted = Solver::inversions(a2, N2) == 0;\n"
    "                        #pragma omp critical(wit)\n"
    "                        { std::string ls; for (int l : s.let) ls += (char)(48 + l);\n"
    "                          fprintf(WITF, \"SEAM ga=%d hq=%d gq=%d letters=%s off=%d K=%d tag=%d wide=%d j=%d hl=%d seamcredit=%d%c\", s.ga, s.hq, s.gq, ls.c_str(), s.off, s.K, s.tag, s.wide, s.j, s.hl, s.cred, 10);\n"
    "                          fprintf(WITF, \"FUNC context=%s tag=%d state=%s statecredit=%d rows=%d%c\", f.ctx.empty() ? \"-\" : f.ctx.c_str(), f.tag, pv.first.c_str(), pv.second, r, 10);\n"
    "                          fprintf(WITF, \"LINE tokens=%d kinds=\", N2); for (int i = 0; i < N2; i++) fputc(WK[i] == 0 ? 'R' : (WK[i] == 1 ? '*' : 'L'), WITF);\n"
    "                          fprintf(WITF, \" part=\"); for (int i = 0; i < N2; i++) fputc(WTOK[i] ? 'f' : 'c', WITF);\n"
    "                          fprintf(WITF, \" rank=\"); for (int i = 0; i < N2; i++) fprintf(WITF, \"%s%d\", i ? \",\" : \"\", rk2[i]);\n"
    "                          fprintf(WITF, \" inversions=%d%c\", Solver::inversions(rk2, N2), 10);\n"
    "                          fprintf(WITF, \"ACCOUNT moves=%d (solver again: %d) cost=%d budget=%d rest=%d sorted=%s monotone=%s%c\", M, M2, 3 * M, pv.second + s.cred, res, sorted ? \"yes\" : \"NO\", mono ? \"yes\" : \"NO\", 10);\n"
    "                          fprintf(WITF, \"MOVES%s%c%c\", mv.c_str(), 10, 10); fflush(WITF); } }\n"
    "                    break; } }\n            if (res < 0) {      // (b): launch from the closing part")
rep("        int tested = 0, passed = 0, failed = 0, und = 0; std::string firstfail, faillist; Solver S;",
    "        int tested = 0, passed = 0, failed = 0, und = 0; std::string firstfail, faillist; Solver S; int wdone = 0;")
rep("    const bool BLOCKS_ON = getenv(\"SEAM_BLOCKS\") != 0;",
    "    const bool BLOCKS_ON = getenv(\"SEAM_BLOCKS\") != 0;\n"
    "    FILE *WITF = getenv(\"SEAM_WITNESS\") ? fopen(getenv(\"SEAM_WITNESS\"), \"w\") : 0; const int WMAX = getenv(\"SEAM_WMAX\") ? atoi(getenv(\"SEAM_WMAX\")) : 3;\n"
    "    const std::string WCTX = std::string(\",\") + (getenv(\"SEAM_WCTX\") ? getenv(\"SEAM_WCTX\") : \"\") + \",\";")
open(os.path.join(D, "seamtest8w.cpp"), "w", encoding="utf-8", newline="\n").write(s)
print("ok")
