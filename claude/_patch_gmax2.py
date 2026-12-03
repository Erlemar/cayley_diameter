W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)
if "GMAX2" not in s:
    rep("static size_t GCAP2 = 8000000;", "static size_t GCAP2 = 8000000; static int GMAX2 = -1;")
    i0 = s.index("static const std::vector<Edge2> &gadgets2(")
    i1 = s.index("// may the last r - rr rows be dropped")
    body = s[i0:i1]
    assert body.count("for (int d = 1; d <= GMAX && !layer.empty(); d++)") == 1 and body.count("else if (d < GMAX)") == 1
    body = body.replace("for (int d = 1; d <= GMAX && !layer.empty(); d++)", "const int GM = GMAX2 > 0 ? GMAX2 : GMAX;\n    for (int d = 1; d <= GM && !layer.empty(); d++)").replace("else if (d < GMAX)", "else if (d < GM)")
    s = s[:i0] + body + s[i1:]
    rep("    if (getenv(\"PROF_GCAP\")) GCAP2 = (size_t)atoll(getenv(\"PROF_GCAP\"));", "    if (getenv(\"PROF_GCAP\")) GCAP2 = (size_t)atoll(getenv(\"PROF_GCAP\"));\n    if (getenv(\"PROF_GMAX2\")) GMAX2 = atoi(getenv(\"PROF_GMAX2\"));      // gadget length of the search with open pairs")
    open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
    print("patched: separate gadget length for the search with open pairs")
