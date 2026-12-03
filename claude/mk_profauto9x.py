"""profauto9x.cpp: profauto9.cpp whose shared gadget and path caches are emptied between two batches when they hold
more than PROF_TCAP entries together (default 3,000,000).  The caches of profauto9 never shrink; at zone 16 they
take about 1 MB for every kept function.  Between batches no thread holds a reference into a cache."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto9.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:100])
    s = s.replace(old, new)
rep("static std::unordered_map<std::string, std::vector<std::pair<std::string, int> > > PCACHE;", "static std::unordered_map<std::string, std::vector<std::pair<std::string, int> > > PCACHE; static size_t TCAP = 3000000; static long long tclears = 0;")
old = "        std::vector<int> batch; while (!pq.empty() && batch.size() < BATCH) {"
rep(old, "        if (GCACHE.size() + PCACHE.size() > TCAP) { std::unordered_map<std::string, std::vector<Edge> >().swap(GCACHE); std::unordered_map<std::string, std::vector<std::pair<std::string, int> > >().swap(PCACHE); tclears++; }\n" + old)
old3 = "    if (getenv(\"PROF_ALPHA\")) ALPHA = atoi(getenv(\"PROF_ALPHA\"));"
rep(old3, old3 + "\n    if (getenv(\"PROF_TCAP\")) TCAP = (size_t)atoll(getenv(\"PROF_TCAP\"));")
open(W + "profauto9x.cpp", "w", encoding="utf-8").write(s)
print("written profauto9x.cpp")
