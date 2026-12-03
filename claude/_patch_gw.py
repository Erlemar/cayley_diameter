# PROF_GW=delta: the credit of a letter (h; g) is CR + delta (g - 1).  With start credit C0 - 1 and delta = 1 the
# total credit of a ring is 3 + T a + (b - a), which is at most 4 + T a + floor((b - a)^2 / 4) for every type.
import re
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
assert "PROF_GW" not in s
a = s.index("static void step(const Node &nd, int l, Node &out) {")
b = s.index("static std::string wordstr", a)
body = s[a:b]
n = len(re.findall(r"\bCR\b", body))
body = re.sub(r"\bCR\b", "CRL", body)
head = "static void step(const Node &nd, int l, Node &out) {"
body = body.replace(head, head + "\n    const int CRL = CR + GW * (LG(l) - 1);", 1)
s = s[:a] + "static int GW = 0;\n" + body + s[b:]
old3 = "    if (getenv(\"PROF_ALPHA\")) ALPHA = atoi(getenv(\"PROF_ALPHA\"));"
assert s.count(old3) == 1
s = s.replace(old3, old3 + "\n    if (getenv(\"PROF_GW\")) GW = atoi(getenv(\"PROF_GW\"));")
open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
print("patched: PROF_GW, uses of CR in step:", n)
