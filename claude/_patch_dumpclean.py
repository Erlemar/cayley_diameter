W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
if "DUMPCLEAN" not in s:
    old = "            for (auto &e : o.f) { int p[12], tr[12]; int r = sunkey(e.first, p, tr); fprintf(fo, \" \"); if (r == 0) fprintf(fo, \"=\");"
    assert s.count(old) == 1, s.count(old)
    s = s.replace(old, "            for (auto &e : o.f) { if (getenv(\"PROF_DUMPCLEAN\") && dirtof(e.first)) continue; int p[12], tr[12]; int r = sunkey(e.first, p, tr); fprintf(fo, \" \"); if (r == 0) fprintf(fo, \"=\");")
    open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
    print("patched: PROF_DUMPCLEAN")
