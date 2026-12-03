"""Patch thin4.cpp in place: the cost of a move becomes a variable MCOST (environment variable THIN4_MC, default 3)
in the plain game (lookahead 0) and in the printed play.  With CR = 7 and THIN4_MC = 6 the rate is 7/6 moves for
each letter."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin4.cpp", encoding="utf-8").read()
old1 = "int v = vP[(size_t)sx * QN + q]; int need = v >= INF - 3 ? INF : v + 3; if (need > CMAX) need = INF; if (need < best) best = need; }"
assert s.count(old1) == 1
s = s.replace(old1, "int v = vP[(size_t)sx * QN + q]; int need = v >= INF - MCOST ? INF : v + MCOST; if (need > CMAX) need = INF; if (need < best) best = need; }")
old2 = "int sl = credit - 3 - (int)vP[sx];"
assert s.count(old2) == 1
s = s.replace(old2, "int sl = credit - MCOST - (int)vP[sx];")
old3 = "else if (kind == 1) { x = to; credit -= 3; moves++; show(x, \"move\"); }"
assert s.count(old3) == 1
s = s.replace(old3, "else if (kind == 1) { x = to; credit -= MCOST; moves++; show(x, \"move\"); }")
old4 = "    const int INF = 255;\n"
assert s.count(old4) == 1
s = s.replace(old4, old4 + "    int MCOST = getenv(\"THIN4_MC\") ? atoi(getenv(\"THIN4_MC\")) : 3;\n")
open(W + "thin4.cpp", "w", encoding="utf-8").write(s)
print("patched thin4.cpp (move cost)")
