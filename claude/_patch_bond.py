# PROF_BONDONLY=1: the only open pairs that a state may have are swaps of two right-movers that form a bond
# (no left-mover between them at the start and the same number of cells).  Everything else has to be closed
# inside a gadget.  Dropping states is sound.
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
assert "BONDONLY" not in s
old = "    int ent[2], nent = 0; int i1 = ddecode(idR, nR, 0, ent, nent); if (i1 < 0) return false; int i2 = ddecode(idL, nL, 1, ent, nent); if (i2 < 0) return false; if (i1 + i2 > DIRT) return false;"
assert s.count(old) == 1
new = old + ("\n    if (BONDONLY) { if (i2 > 0) return false; for (int t = 0; t < nent; t++) { int e = ent[t]; int x = (e >> 2) & 31, sh = e & 3; if (sh != 1) return false;"
             " if (x + 1 >= z.r || z.g[x] != 0 || z.c[x] != z.c[x + 1]) return false; } }")
s = s.replace(old, new)
old2 = "static inline int dent(int type, int x, int shape) { return (type << 7) | (x << 2) | shape; }"
assert s.count(old2) == 1
s = s.replace(old2, "static int BONDONLY = 0;\n" + old2)
old3 = "    if (getenv(\"PROF_ALPHA\")) ALPHA = atoi(getenv(\"PROF_ALPHA\"));"
assert s.count(old3) == 1
s = s.replace(old3, old3 + "\n    if (getenv(\"PROF_BONDONLY\")) BONDONLY = atoi(getenv(\"PROF_BONDONLY\"));")
open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
print("patched: PROF_BONDONLY")
