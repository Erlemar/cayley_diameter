# SEAM_ANYTAG=1: the functions come from a search without tags; a seam then has to pass for the functions of every tag
rep("        for (size_t fi = 0; fi < fns.size(); fi++) { const Fn &f = fns[fi]; if (f.tag != s.tag) continue;",
    "        for (size_t fi = 0; fi < fns.size(); fi++) { const Fn &f = fns[fi]; if (!ANYTAG && f.tag != s.tag) continue;")
rep("static const int GUARD = 2; static int TT = 4; static bool okplain = true, okwide = false;", "static const int GUARD = 2; static int TT = 4; static bool okplain = true, okwide = false; static int ANYTAG = 0;")
rep("    if (getenv(\"SEG_T\")) TT = atoi(getenv(\"SEG_T\"));\n", "    if (getenv(\"SEG_T\")) TT = atoi(getenv(\"SEG_T\"));\n    if (getenv(\"SEAM_ANYTAG\")) ANYTAG = atoi(getenv(\"SEAM_ANYTAG\"));\n")
