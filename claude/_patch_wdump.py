W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)
if "PROF_WDUMP" not in s:
    rep("                printf(\" %d/%d\", b1, b2 == NOV ? -99 : b2); if (b1 < 0 && b2 == NOV) { printf(\" EMPTY at letter %zu\", s + 1); break; } cur = nx; }",
        "                printf(\" %d/%d\", b1, b2 == NOV ? -99 : b2); if (b1 < 0 && b2 == NOV) { printf(\" EMPTY at letter %zu\", s + 1); break; } cur = nx; wtag = (wtag + LG(word[s])) % 3;\n"
        "                if (wfo) { const Node &o = cur; fprintf(wfo, \"%d \", wtag); for (int x : o.ctx) fprintf(wfo, \"%d\", x); fprintf(wfo, \" %zu\", s + 1);\n"
        "                    for (auto &e : o.f) { int p[12], tr[12]; int r = sunkey(e.first, p, tr); fprintf(wfo, \" \"); if (r == 0) fprintf(wfo, \"=\"); for (int i = 0; i < r; i++) { fprintf(wfo, \"%d\", p[i]); if (tr[i] >= 0) fprintf(wfo, \"%d\", tr[i]); else fprintf(wfo, \"-\"); } if (dirtof(e.first)) fprintf(wfo, \"~%llx\", dirtof(e.first)); fprintf(wfo, \":%d\", e.second); }\n"
        "                    for (int x = 0; x < 6; x++) for (int y = 0; y < 6; y++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) if (o.V[vidx(x, y, a, b)] != NOV) fprintf(wfo, \" V%d%d%d%d:%d\", x, y, a, b, (int)o.V[vidx(x, y, a, b)]);\n"
        "                    for (int x = 0; x < 6; x++) for (int a = 0; a < VA; a++) for (int b = 0; b < VA; b++) if (o.V1[widx(x, a, b)] != NOV) fprintf(wfo, \" W%d%d%d:%d\", x, a, b, (int)o.V1[widx(x, a, b)]);\n"
        "                    fprintf(wfo, \"%c\", 10); } }\n"
        "            if (wfo) fclose(wfo);")
    rep("            printf(\"credit game: zone %d, %d for a letter, cap %d, start %d; best credit (ordinary states / deferred values) after each letter:\", TW, CR, CMAX, C0);",
        "            printf(\"credit game: zone %d, %d for a letter, cap %d, start %d; best credit (ordinary states / deferred values) after each letter:\", TW, CR, CMAX, C0);\n"
        "            FILE *wfo = getenv(\"PROF_WDUMP\") ? fopen(getenv(\"PROF_WDUMP\"), \"w\") : 0; int wtag = 0;      // the functions of this word, in the format of PROF_DUMP")
    open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
    print("patched: dump of the functions of one word")
