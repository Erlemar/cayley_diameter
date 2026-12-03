# nine letters: the digits 6, 7, 8 are the rows that skip nobody, (0;0), (0;1), (0;2)
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)
assert "static const int NL = 9" not in s
rep("static inline int LH(int d) { return d / 3 + 1; }", "static const int NL = 9;      // letters: digit 3 (h - 1) + g for h = 1, 2; digits 6, 7, 8 are (0;0), (0;1), (0;2)\nstatic inline int LH(int d) { return d < 6 ? d / 3 + 1 : 0; }")
rep("static const int VA = 5, NV = 36 * VA * VA, NV1 = 6 * VA * VA;", "static const int VA = 5, NV = NL * NL * VA * VA, NV1 = NL * VA * VA;")
rep("static inline int vidx(int x, int y, int a, int b) { return ((x * 6 + y) * VA + a) * VA + b; }", "static inline int vidx(int x, int y, int a, int b) { return ((x * NL + y) * VA + a) * VA + b; }")
rep("snprintf(b, sizeof b, \"%d;%d \", l / 3 + 1, l % 3);", "snprintf(b, sizeof b, \"%d;%d \", LH(l), LG(l));")
rep("w[i] = (int)(c % 6); c /= 6;", "w[i] = (int)(c % NL); c /= NL;")
import re
n1 = len(re.findall(r"for \(int ([xyl]) = 0; \1 < 6; \1\+\+\)", s))
s = re.sub(r"for \(int ([xyl]) = 0; \1 < 6; \1\+\+\)", r"for (int \1 = 0; \1 < NL; \1++)", s)
print("letter loops changed:", n1)
left = [l[:160] for l in s.split("\n") if re.search(r"< 6\b", l)]
print("remaining '< 6':", left[:6])
open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
t = open(W + "profauto9_loop.txt", encoding="utf-8").read()
n2 = len(re.findall(r"for \(int l = 0; l < 6; l\+\+\)", t))
t = re.sub(r"for \(int l = 0; l < 6; l\+\+\)", "for (int l = 0; l < NL; l++)", t)
print("loop file: letter loops changed:", n2, "; remaining:", [l[:120] for l in t.split("\n") if re.search(r"< 6\b", l)][:4])
open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
