"""Patch thin4.cpp in place: in word mode with verbose >= 3 and a safe start, print a play of the player that keeps
the largest slack (credit minus the value of the state), for NPLAY letters (environment variable THIN4_PLAY,
default 24)."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin4.cpp", encoding="utf-8").read()
old = "    int worststart = 0;"
assert s.count(old) == 1
new = (
"    if (LOOK == 0 && !WORD.empty() && verbose >= 3 && vA[start] < INF) {\n"
"        int nplay = getenv(\"THIN4_PLAY\") ? atoi(getenv(\"THIN4_PLAY\")) : 24; int x = start; int credit = vA[start]; int moves = 0, letters = 0;\n"
"        auto show = [&](int id, const char *what) { const Cfg &c = cfgs[id]; printf(\"%-9s credit %2d  \", what, credit); for (int i = 0; i < c.n; i++) printf(\" %c%d\", c.ty[i] ? 108 : 82, (int)c.rk[i]); printf(\"%c\", 10); };\n"
"        printf(\"a play with the largest slack (R = right-mover, l = left-mover, number = target rank):%c\", 10); show(x, \"start\");\n"
"        while (letters < nplay) {\n"
"            // options: stop (kind 0), move (1), drop (2)\n"
"            int bestslack = -1000, kind = -1, to = -1;\n"
"            for (int sx : dr_succ[x]) { int sl = credit - (int)vP[sx]; if (vP[sx] < INF && sl >= 0 && sl > bestslack) { bestslack = sl; kind = 2; to = sx; } }\n"
"            if (let_succ[(size_t)x * 6] != -3 && vA[x] < INF && credit - (int)vA[x] >= 0 && credit - (int)vA[x] > bestslack) { bestslack = credit - (int)vA[x]; kind = 0; }\n"
"            for (int sx : mv_succ[x]) { int sl = credit - 3 - (int)vP[sx]; if (vP[sx] < INF && sl >= 0 && sl > bestslack) { bestslack = sl; kind = 1; to = sx; } }\n"
"            if (kind < 0) { printf(\"no safe option (should not happen)%c\", 10); break; }\n"
"            if (kind == 2) { x = to; show(x, \"drop\"); }\n"
"            else if (kind == 1) { x = to; credit -= 3; moves++; show(x, \"move\"); }\n"
"            else { int l = WORD[cfgs[x].hprev / 8]; int sx = let_succ[(size_t)x * 6 + l]; if (sx < 0) { printf(\"letter does not fit%c\", 10); break; } x = sx; credit = std::min(credit + CR + LAM * (1 - l % 3), CMAX); letters++; char buf[16]; snprintf(buf, sizeof buf, \"read %d;%d\", l / 3 + 1, l % 3); show(x, buf); }\n"
"        }\n"
"        printf(\"letters %d, moves %d%c\", letters, moves, 10);\n"
"    }\n")
s = s.replace(old, new + old)
open(W + "thin4.cpp", "w", encoding="utf-8").write(s)
print("patched thin4.cpp (play)")
