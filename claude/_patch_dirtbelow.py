# PROF_DIRTBELOW=theta: a function keeps its states with open pairs only while its best state without open pairs
# has less credit than theta.  Dropping states is always sound (the function gets weaker).
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
assert "DIRTBELOW" not in s
old = "            tadd(2, t2);\n        } }\n}\n"
assert s.count(old) == 1, s.count(old)
new = ("            tadd(2, t2);\n        } }\n"
       "    if (DIRTBELOW > 0 && DIRT > 0) { int bc = NOV; for (auto &e : out.f) if (!dirtof(e.first) && e.second > bc) bc = e.second;\n"
       "        if (bc >= DIRTBELOW) { for (auto it = out.f.begin(); it != out.f.end(); ) { if (dirtof(it->first)) it = out.f.erase(it); else ++it; } } }\n"
       "}\n")
s = s.replace(old, new)
old2 = "static void step(const Node &nd, int l, Node &out) {"
assert s.count(old2) == 1
s = s.replace(old2, "static int DIRTBELOW = 0;\n" + old2)
old3 = "    if (getenv(\"PROF_ALPHA\")) ALPHA = atoi(getenv(\"PROF_ALPHA\"));"
assert s.count(old3) == 1
s = s.replace(old3, old3 + "\n    if (getenv(\"PROF_DIRTBELOW\")) DIRTBELOW = atoi(getenv(\"PROF_DIRTBELOW\"));")
open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
print("patched: PROF_DIRTBELOW")
