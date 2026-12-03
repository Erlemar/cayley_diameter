W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)
if "MACW" not in s:
    rep("static int MACMAX = 6;", "static int MACMAX = 6, MACW = 6, MACMIN = 1;      // largest cost, largest window and least cost of the macro edges that are used")
    assert s.count("for (int w = 2; w <= 6 && w <= m; w++) for (int o = 0; o + w <= m; o++) {") == 2
    s = s.replace("for (int w = 2; w <= 6 && w <= m; w++) for (int o = 0; o + w <= m; o++) {", "for (int w = 2; w <= MACW && w <= m; w++) for (int o = 0; o + w <= m; o++) {")
    assert s.count("if (mc.second > MACMAX) continue;") == 2
    s = s.replace("if (mc.second > MACMAX) continue;", "if (mc.second > MACMAX || mc.second < MACMIN) continue;")
    rep("    if (getenv(\"PROF_MACMAX\")) MACMAX = atoi(getenv(\"PROF_MACMAX\"));", "    if (getenv(\"PROF_MACMAX\")) MACMAX = atoi(getenv(\"PROF_MACMAX\"));\n    if (getenv(\"PROF_MACW\")) MACW = atoi(getenv(\"PROF_MACW\"));\n    if (getenv(\"PROF_MACMIN\")) MACMIN = atoi(getenv(\"PROF_MACMIN\"));")
    open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
    print("patched: limits for the macro edges")
