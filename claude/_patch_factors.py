W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)
if "PROF_FACTORS" not in s:
    rep("static bool tight(const int *ctx, int nctx, int l) {\n",
        "// optional restriction of the language: only words all of whose factors of FK letters (in ring order, the newest\n"
        "// letter first) are in a given list (PROF_FACTORS); shorter beginnings must be parts of listed factors\n"
        "#include <set>\nstatic std::set<std::string> FACT, FACTSUB; static int FK = 0;\n"
        "static bool tight0(const int *ctx, int nctx, int l);\n"
        "static bool tight(const int *ctx, int nctx, int l) {\n"
        "    if (!tight0(ctx, nctx, l)) return false;\n"
        "    if (FK == 0) return true;\n"
        "    std::string w; w += (char)(48 + l); for (int i = 0; i < nctx && (int)w.size() < FK; i++) w += (char)(48 + ctx[i]);\n"
        "    return (int)w.size() == FK ? FACT.count(w) > 0 : FACTSUB.count(w) > 0;\n"
        "}\n"
        "static bool tight0(const int *ctx, int nctx, int l) {\n")
    rep("    if (getenv(\"PROF_TAGS\")) TAGS = atoi(getenv(\"PROF_TAGS\"));",
        "    if (getenv(\"PROF_TAGS\")) TAGS = atoi(getenv(\"PROF_TAGS\"));\n"
        "    if (getenv(\"PROF_FACTORS\")) { FILE *ff = fopen(getenv(\"PROF_FACTORS\"), \"r\"); if (!ff) { fprintf(stderr, \"cannot read the list of factors%c\", 10); return 1; } char fb[64];\n"
        "        while (fscanf(ff, \"%63s\", fb) == 1) { std::string w(fb); FK = (int)w.size(); FACT.insert(w); for (size_t i = 0; i < w.size(); i++) for (size_t len = 1; i + len <= w.size(); len++) FACTSUB.insert(w.substr(i, len)); }\n"
        "        fclose(ff); fprintf(stderr, \"factors: %zu of length %d%c\", FACT.size(), FK, 10); if (MINDEP < FK - 1) MINDEP = FK - 1; }")
    open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
    print("patched: language given by a list of factors")
