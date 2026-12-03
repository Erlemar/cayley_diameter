W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
new = open(W + "gadgets2_fast.txt", encoding="utf-8").read()
i0 = s.index("// classification of an arrangement: is it a state")
i1 = s.index("// may the last r - rr rows be dropped")
assert "static std::vector<std::pair<int, int> > MT[7][64];" not in s
s = s[:i0] + new + s[i1:]
old = "while (fscanf(fm, \"%d %15s %15s %d\", &w, sb, sa, &c) == 4) { MACRO[sb].push_back(std::make_pair(std::string(sa), c)); cnt++; }"
assert s.count(old) == 1
s = s.replace(old, "while (fscanf(fm, \"%d %15s %15s %d\", &w, sb, sa, &c) == 4) { MACRO[sb].push_back(std::make_pair(std::string(sa), c)); cnt++; int mb = 0, ma = 0; for (int j = 0; j < w; j++) { if (sb[j] == 49) mb |= 1 << j; if (sa[j] == 49) ma |= 1 << j; } if (w <= 6) MT[w][mb].push_back(std::make_pair(ma, c)); }")
open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
print("patched: faster search with open pairs")
