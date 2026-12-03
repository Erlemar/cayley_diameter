"""Builds lapcert3.cpp from lapcert.cpp: the lap 1 strategy only (no clean drops, no second lap), with the internal
moves of every answer, for the replay on real tokens (strat_replay.py)."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "lapcert.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old)
    s = s.replace(old, new)
rep("BUDG = 1; DUMPOK = 1; CLEAN = 1;", "BUDG = 1; DUMPOK = 1; CLEAN = 0;")
a = s.index("    // ---- lap 2: ranks\n"); b = s.index("    // ---- lap 1: safe set inside the ranked configurations\n")
s = s[:a] + "    std::vector<char> isacc(N, 0); std::vector<int> rank(N, 0);\n" + s[b:]
a = s.index("    // ---- lap 2 table for everything reachable\n"); b = s.index("    fclose(fo);\n    printf(\"lap 2 table:")
c = s.index("    return 0;\n}", b)
s = s[:a] + "    fclose(fo);\n" + s[c:]
rep("usage: lapcert BMOD", "usage: lapcert3 BMOD", 2)
open(W + "lapcert3.cpp", "w", encoding="utf-8").write(s)
print("written lapcert3.cpp")
