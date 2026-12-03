"""Patch thin4.cpp in place (leftward stream game): credit per letter depends on the gap, CR + LAM * (1 - g), so that
balanced words get CR on average; the adversary is restricted to block-free words."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin4.cpp", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old)
    s = s.replace(old, new)


rep("static int CR = 4, CMAX = 12, WMAX = 11, TT = 4;", "static int CR = 4, CMAX = 12, WMAX = 11, TT = 4, LAM = 0, BLOCKFREE = 1;")
# block-free: reading leftwards, letter (h; g): g = left-movers between this right-mover and the one read before.
# three right-movers in a row with equal h: this letter and the previous one both have g = 0 and all three h are equal.
# keep in hprev: bits 0-1 h, bit 2 = "this letter has g = 0 and the same h as the letter before", phase above.
rep("    int hp = c.hprev & 3;\n    if (hp && !(g <= hp && hp <= g + h)) return false;\n    std::vector<int> keys, ty;",
    "    int hp = c.hprev & 3;\n    if (hp && !(g <= hp && hp <= g + h)) return false;\n"
    "    if (BLOCKFREE && (c.hprev & 4) && g == 0 && hp == h) return false;\n    std::vector<int> keys, ty;")
rep("d.hprev = h + 4 * (WORD.empty() ? 0 : ((c.hprev / 4 + 1) % (int)WORD.size()));\n    return true;",
    "d.hprev = h + ((hp && g == 0 && hp == h) ? 4 : 0) + 8 * (WORD.empty() ? 0 : ((c.hprev / 8 + 1) % (int)WORD.size()));\n    return true;")
rep("        if (!WORD.empty() && WORD[c.hprev / 4] != l) { let_succ[(size_t)id * 6 + l] = -1; continue; }",
    "        if (!WORD.empty() && WORD[c.hprev / 8] != l) { let_succ[(size_t)id * 6 + l] = -1; continue; }\n"
    "        if (BLOCKFREE && (c.hprev & 4) && g == 0 && (c.hprev & 3) == h) { let_succ[(size_t)id * 6 + l] = -1; continue; }")
# a letter after which no letter is legal must not count as a win: tight words can always be continued except by the block rule;
# (h = 1 twice in a row with gap 0 can still be followed by a letter with gap >= 1, so no dead end arises here)
rep("                if (s == -2 || s == -3) need = INF; else { int v = vP[s]; need = v > CMAX ? INF : std::max(0, v - CR); }",
    "                if (s == -2 || s == -3) need = INF; else { int v = vP[s]; int cr = CR + LAM * (1 - l % 3); need = v > CMAX ? INF : std::max(0, v - cr); }")
rep("if (argc > 6) for (const char *q = argv[6]; *q; q++) WORD.push_back(*q - 48);",
    "if (argc > 6 && strcmp(argv[6], \"-\") != 0) for (const char *q = argv[6]; *q; q++) WORD.push_back(*q - 48);\n"
    "    if (argc > 7) LAM = atoi(argv[7]); if (argc > 8) BLOCKFREE = atoi(argv[8]);")
rep("// usage: thin4 CR CMAX WMAX [T=4] [verbose=0] [periodic word of letters (h-1)*3+g]",
    "// usage: thin4 CR CMAX WMAX [T=4] [verbose=0] [periodic word of letters (h-1)*3+g, or -] [LAM=0] [BLOCKFREE=1]\n"
    "// credit for a letter with gap g: CR + LAM * (1 - g)")
open(W + "thin4.cpp", "w", encoding="utf-8").write(s)
print("patched thin4.cpp")
