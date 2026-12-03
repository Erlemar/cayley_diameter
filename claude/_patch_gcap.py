W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)
if "GCAP2" not in s:
    rep("static std::unordered_map<std::string, std::vector<Edge2> > GCACHE2;", "static std::unordered_map<std::string, std::vector<Edge2> > GCACHE2; static size_t GCAP2 = 8000000;      // at most this many cached searches (PROF_GCAP)")
    rep("""      { auto it2 = GCACHE2.find(key); if (it2 == GCACHE2.end()) { std::vector<Edge2> &v = GCACHE2[key]; v.swap(out); res = &v; gcalls += 1; gnodes += mynodes; } else res = &it2->second; }
      return *res; };""",
        """      { auto it2 = GCACHE2.find(key); if (it2 != GCACHE2.end()) res = &it2->second; else if (GCACHE2.size() < GCAP2) { std::vector<Edge2> &v = GCACHE2[key]; v.swap(out); res = &v; gcalls += 1; gnodes += mynodes; } else { gcalls += 1; gnodes += mynodes; } }
      if (res) return *res;
      static thread_local std::vector<Edge2> tl; tl.swap(out); return tl; };      // not cached: valid until the next call of this thread""")
    rep("    if (getenv(\"PROF_DIRT\")) DIRT = atoi(getenv(\"PROF_DIRT\"));", "    if (getenv(\"PROF_DIRT\")) DIRT = atoi(getenv(\"PROF_DIRT\"));\n    if (getenv(\"PROF_GCAP\")) GCAP2 = (size_t)atoll(getenv(\"PROF_GCAP\"));")
    open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
    print("patched: bounded cache")
