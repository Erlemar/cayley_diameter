"""Patch thin4r.cpp in place: the adversary is restricted to block-free words (no three letters with gaps 0, 0 after
the first and equal h, i.e. no three right-movers in a row with the same skip)."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin4r.cpp", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old)
    s = s.replace(old, new)


rep("static int CR = 4, CMAX = 12, WMAX = 11, TT = 4;", "static int CR = 4, CMAX = 12, WMAX = 11, TT = 4, BLOCKFREE = 1;")
rep("    if (hp && !(c.gprev <= h && h <= c.gprev + hp)) return false;       // tight: g_prev <= h <= g_prev + h_prev\n",
    "    int gp = c.gprev & 3;\n"
    "    if (hp && !(gp <= h && h <= gp + hp)) return false;       // tight: g_prev <= h <= g_prev + h_prev\n"
    "    if (BLOCKFREE && (c.gprev & 4) && gp == 0 && hp == h) return false;   // third right-mover in a row with the same h\n")
rep("d.gprev = g;\n    return true;",
    "d.gprev = g | ((hp && gp == 0 && hp == h) ? 4 : 0);   // bit 4: this right-mover stands next to the one before, same h\n    return true;")
rep("        if ((c.hprev & 3) && !(c.gprev <= h && h <= c.gprev + (c.hprev & 3))) { let_succ[(size_t)id * 6 + l] = -1; continue; }",
    "        if ((c.hprev & 3) && !((c.gprev & 3) <= h && h <= (c.gprev & 3) + (c.hprev & 3))) { let_succ[(size_t)id * 6 + l] = -1; continue; }\n"
    "        if (BLOCKFREE && (c.gprev & 4) && (c.gprev & 3) == 0 && (c.hprev & 3) == h) { let_succ[(size_t)id * 6 + l] = -1; continue; }")
open(W + "thin4r.cpp", "w", encoding="utf-8").write(s)
print("patched thin4r.cpp")
