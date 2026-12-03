"""Patch thin4.cpp in place: with verbose >= 2 and LOOK = 0, print one line of play in which the adversary wins as
fast as it can and the player holds out as long as it can (ranks = iteration at which a state became losing)."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
BS = chr(92)
s = open(W + "thin4.cpp", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old)
    s = s.replace(old, new)


rep("    std::vector<unsigned char> vA(N * QN, 0), vP(N * QN, 0);\n",
    "    std::vector<unsigned char> vA(N * QN, 0), vP(N * QN, 0);\n"
    "    std::vector<unsigned char> rkA, rkP; if (verbose >= 2 && LOOK == 0) { rkA.assign(N, 0); rkP.assign(N, 0); }\n")
rep("                if (worst != vA[i]) { vA[i] = (unsigned char)worst; ch = true; }\n",
    "                if (worst != vA[i]) { vA[i] = (unsigned char)worst; ch = true; if (!rkA.empty() && worst >= INF && !rkA[i]) rkA[i] = (unsigned char)std::min(iter, 250); }\n")
rep("                if (best != vP[(size_t)id * QN + q]) { vP[(size_t)id * QN + q] = (unsigned char)best; ch = true; }\n",
    "                if (best != vP[(size_t)id * QN + q]) { vP[(size_t)id * QN + q] = (unsigned char)best; ch = true; if (!rkP.empty() && best >= INF && !rkP[id]) rkP[id] = (unsigned char)std::min(iter, 250); }\n")
old = "    size_t fin = 0, live = 0;      // states (configuration, queue) whose first queued letter can really follow\n"
new = (
"    if (!rkA.empty() && vA[start] >= INF) {\n"
"        auto show = [&](int id) { const Cfg &c = cfgs[id]; for (int i = 0; i < c.n; i++) printf(\"%c%d \", c.ty[i] ? 108 : 82, (int)c.rk[i]); };\n"
"        printf(\"a line of play (R = right-mover, l = left-mover, number = target rank; credit shown after each step):%c\", 10);\n"
"        int cur = start; int credit = 0;\n"
"        for (int step = 0; step < 40; step++) {\n"
"            // adversary: the letter after which the player loses soonest\n"
"            int bl = -1, br = 1000;\n"
"            for (int l = 0; l < 6; l++) { int sx = let_succ[(size_t)cur * 6 + l]; if (sx == -1) continue; if (sx == -2 || sx == -3) { bl = l; br = -1; break; }\n"
"                int need = vP[sx] > CMAX ? INF : std::max(0, (int)vP[sx] - (CR + LAM * (1 - l % 3)));\n"
"                if (need >= INF || need > credit) { int r = vP[sx] >= INF ? rkP[sx] : 0; if (r < br) { br = r; bl = l; } } }\n"
"            if (bl < 0) { printf(\"  the adversary has no winning letter here%c\", 10); break; }\n"
"            int sx = let_succ[(size_t)cur * 6 + bl];\n"
"            if (sx < 0) { printf(\"  letter %d;%d: the window overflows%c\", bl / 3 + 1, bl % 3, 10); break; }\n"
"            credit = std::min(credit + CR + LAM * (1 - bl % 3), CMAX);\n"
"            printf(\"  letter %d;%d  credit %2d   \", bl / 3 + 1, bl % 3, credit); show(sx); printf(\"%c\", 10);\n"
"            // player: moves and drops as long as possible towards the state that loses latest\n"
"            int x = sx; bool passed = false;\n"
"            for (int guard = 0; guard < 60 && !passed; guard++) {\n"
"                int best = -1, bestr = -1, kind = 0;      // kind 1 move, 2 drop, 3 pass\n"
"                if (let_succ[(size_t)x * 6] != -3) { int r = vA[x] >= INF ? rkA[x] : 255; if (vA[x] < INF && vA[x] <= credit) r = 255; if (r > bestr) { bestr = r; best = x; kind = 3; } }\n"
"                for (int y : dr_succ[x]) { int r = vP[y] >= INF ? rkP[y] : (vP[y] <= credit ? 255 : 254); if (r > bestr) { bestr = r; best = y; kind = 2; } }\n"
"                if (credit >= 3) for (int y : mv_succ[x]) { int r = vP[y] >= INF ? rkP[y] : (vP[y] + 3 <= credit ? 255 : 254); if (r > bestr) { bestr = r; best = y; kind = 1; } }\n"
"                if (best < 0) { printf(\"     the player is stuck%c\", 10); passed = true; cur = -1; break; }\n"
"                if (kind == 3) { passed = true; cur = x; }\n"
"                else { if (kind == 1) credit -= 3; x = best; printf(\"     %s  credit %2d   \", kind == 1 ? \"move\" : \"drop\", credit); show(x); printf(\"%c\", 10); }\n"
"            }\n"
"            if (cur < 0) break;\n"
"        }\n"
"    }\n")
rep(old, new + old)
open(W + "thin4.cpp", "w", encoding="utf-8").write(s)
print("patched thin4.cpp (line of play)")
