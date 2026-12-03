"""Builds thin14.cpp from thin13.cpp: two closing sequences for the flat context (lambda* after R_(q+1), or after
R_(q+2)); the closing test of a node passes when one of them can be finished.  Counts the nodes where only the
second works and where none works."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin13.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:80])
    s = s.replace(old, new)
rep("// thin13 (built by mk_thin13.py", "// thin14 (built by mk_thin14.py from thin13.cpp): two closing sequences, A (lambda* after R_(q+1)) and\n// B (lambda* after R_(q+2): late(0;1), lam(0;0), std(1;0), std(1;1)); a closing test passes when A or B can be finished.\n// thin13 (built by mk_thin13.py")
rep("static const CL CLOSING[NCL] = { {1, 1, 1, 0}, {0, 0, 1, 0}, {2, 0, 0, 1}, {0, 1, 0, 0} };",
    "static const int NSEQ = 2;\nstatic const CL CLSEQ[NSEQ][NCL] = { { {1, 1, 1, 0}, {0, 0, 1, 0}, {2, 0, 0, 1}, {0, 1, 0, 0} }, { {1, 0, 1, 0}, {2, 0, 0, 1}, {0, 1, 0, 0}, {0, 1, 1, 0} } };\nstatic const int FUTSEQ[NSEQ][NCL + 1] = { { 0, 12, 8, 3, 0 }, { 0, 11, 6, 3, 0 } };\nstatic int CURSEQ = 0;\n#pragma omp threadprivate(CURSEQ)\n#define CLOSING (CLSEQ[CURSEQ])")
# the closing test: loop over the sequences
old = "                s_ctests++; int best = -1000;\n                static const int FUT[NCL + 1] = { 0, 12, 8, 3, 0 };     // crossings that the closing letters still to come bring\n"
rep(old, "                s_ctests++; int best = -1000; int usedseq = -1;\n                for (int sq = 0; sq < NSEQ && best < 0; sq++) { CURSEQ = sq; const int *FUT = FUTSEQ[sq];\n")
old = "                for (int bi = 0; bi < (int)cb.size(); bi++) cb[bi].clear();\n                if (found) best = CR * NCL - foundkey;\n"
rep(old, "                for (int bi = 0; bi < (int)cb.size(); bi++) cb[bi].clear();\n                if (found) { best = CR * NCL - foundkey; usedseq = sq; }\n                }\n                CURSEQ = 0; if (usedseq == 1) s_second++;\n")
rep("        size_t s_pruned = 0, s_tested = 0, s_maxfull = 0, s_ctests = 0, s_cfail = 0; int s_min = 1000, s_slack = 1000;",
    "        size_t s_pruned = 0, s_tested = 0, s_maxfull = 0, s_ctests = 0, s_cfail = 0, s_second = 0; int s_min = 1000, s_slack = 1000;")
rep("reduction(+:s_pruned,s_tested,s_ctests,s_cfail)", "reduction(+:s_pruned,s_tested,s_ctests,s_cfail,s_second)")
rep("        pruned += s_pruned; tested += s_tested; closetests += s_ctests; closefail += s_cfail;", "        pruned += s_pruned; tested += s_tested; closetests += s_ctests; closefail += s_cfail; closesecond += s_second;")
rep("size_t maxgens = 1, maxfull = 1, pruned = 0, tested = 0, dupes = 0, closetests = 0, closefail = 0;", "size_t maxgens = 1, maxfull = 1, pruned = 0, tested = 0, dupes = 0, closetests = 0, closefail = 0, closesecond = 0;")
rep("closing tests %zu failed %zu, least slack %d%c\", head, f_off.size() - 1, pruned, maxgens, (double)g_id.size() / (f_off.size() - 1), maxfull, mincredit, depth[head - 1], closetests, closefail, minslack, 10);",
    "closing tests %zu (only the second sequence works: %zu) failed %zu, least slack %d%c\", head, f_off.size() - 1, pruned, maxgens, (double)g_id.size() / (f_off.size() - 1), maxfull, mincredit, depth[head - 1], closetests, closesecond, closefail, minslack, 10);")
rep("    printf(\"closing tests %zu, failed %zu, least slack of a passed test %d%c\", closetests, closefail, minslack, 10);",
    "    printf(\"closing tests %zu, only the second sequence works %zu, failed %zu, least slack of a passed test %d%c\", closetests, closesecond, closefail, minslack, 10);")
open(W + "thin14.cpp", "w", encoding="utf-8").write(s)
print("written thin14.cpp")
