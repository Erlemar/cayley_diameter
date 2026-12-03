W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
t = open(W + "mk_seamtest7.py", encoding="utf-8").read()
marker = "open(W + \"seamtest7.cpp\", \"w\", encoding=\"utf-8\").write(s)"
add = ("# states with open pairs (a code after a tilde) are not used by the closing tests\n"
       "rep(\"std::string ps(tok, c - tok); if (ps == \\\"=\\\") ps = \\\"\\\"; f.prof.push_back(std::make_pair(ps, atoi(c + 1))); }\",\n"
       "    \"std::string ps(tok, c - tok); if (ps.find((char)126) != std::string::npos) continue; if (ps == \\\"=\\\") ps = \\\"\\\"; f.prof.push_back(std::make_pair(ps, atoi(c + 1))); }\")\n")
assert t.count(marker) == 1
if "open pairs (a code after a tilde)" not in t:
    t = t.replace(marker, add + marker)
    open(W + "mk_seamtest7.py", "w", encoding="utf-8").write(t)
    print("mk_seamtest7.py extended")
