# seamtest8c.cpp = seamtest8b.cpp with the two triple exclusions at the seam/function junction made conditional on
# block-free mode (found by Codex, 2026-11-28: lines 185-186 skipped legal contexts under SEAM_BLOCKS=1), a filter
# SEAM_ONLY (comma-separated letter strings of the seams to keep), and the tested count written to the fail list
# so that a seam without any tested function can never count as passing.
import os
D = os.path.dirname(os.path.abspath(__file__))
s = open(os.path.join(D, "seamtest8b.cpp"), encoding="utf-8").read()
def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a)
    s = s.replace(a, b)
rep("            if (d >= 1 && gK1 == 0 && gK == 0 && hK1 == hK && hK == rowh[0]) continue;",
    "            if (!BLOCKS_ON && d >= 1 && gK1 == 0 && gK == 0 && hK1 == hK && hK == rowh[0]) continue;")
rep("            if (d >= 2 && gK == 0 && rowg[0] == 0 && hK == rowh[0] && rowh[0] == rowh[1]) continue;",
    "            if (!BLOCKS_ON && d >= 2 && gK == 0 && rowg[0] == 0 && hK == rowh[0] && rowh[0] == rowh[1]) continue;")
rep("    printf(\"functions: %zu, seams %zu, threads %d%c\", fns.size(), seams.size(), omp_get_max_threads(), 10); fflush(stdout);",
    "    const bool BLOCKS_ON = getenv(\"SEAM_BLOCKS\") != 0;\n"
    "    if (getenv(\"SEAM_ONLY\")) { std::string only = std::string(\",\") + getenv(\"SEAM_ONLY\") + \",\"; std::vector<Seam> keep;\n"
    "        for (const Seam &sm : seams) { std::string k = \",\"; for (int l : sm.let) k += (char)(48 + l); k += \",\"; if (only.find(k) != std::string::npos) keep.push_back(sm); } seams.swap(keep); }\n"
    "    printf(\"functions: %zu, seams %zu, threads %d%c\", fns.size(), seams.size(), omp_get_max_threads(), 10); fflush(stdout);")
# a seam with no tested function gets the empty failing context, which fails every window
rep("failline[si] = std::string(hk) + \" \" + faillist; }",
    "failline[si] = std::string(hk) + \" \" + (tested == 0 ? std::string(\"-?\") : faillist); }")
open(os.path.join(D, "seamtest8c.cpp"), "w", encoding="utf-8", newline="\n").write(s)
print("ok")
