# SEAM_BONUS=B: every closing part gets B more units of credit.  Sound for rings with floor((b - a)^2 / 4) >= B,
# because their budget is floor((X + 4)/3) with X = ab + floor((b - a)^2 / 4).
rep("s.cred = TT * (K + 1) + (s.wide ? TT - 3 : 0);", "s.cred = TT * (K + 1) + (s.wide ? TT - 3 : 0) + BONUS;")
rep("static int ANYTAG = 0;", "static int ANYTAG = 0, BONUS = 0;")
rep("    if (getenv(\"SEAM_ANYTAG\")) ANYTAG = atoi(getenv(\"SEAM_ANYTAG\"));\n", "    if (getenv(\"SEAM_ANYTAG\")) ANYTAG = atoi(getenv(\"SEAM_ANYTAG\"));\n    if (getenv(\"SEAM_BONUS\")) BONUS = atoi(getenv(\"SEAM_BONUS\"));\n")
