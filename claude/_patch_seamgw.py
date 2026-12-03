# SEAM_GW=delta: the closing part gets the gap-weighted credit of its letters, T + delta (g - 1) for each of them
# (rho*, the K letters on its right, and R_(q-1) in a wide seam).  To be used with functions of a reading search
# that ran with PROF_GW=delta and start credit C0 - 1.
rep("s.cred = TT * (K + 1) + (s.wide ? TT - 3 : 0) + BONUS;", "s.cred = TT * (K + 1) + (s.wide ? TT - 3 : 0) + BONUS + SGW * (sg - (K + 1) + (s.wide ? s.ga - 1 : 0));")
rep("static int ANYTAG = 0, BONUS = 0;", "static int ANYTAG = 0, BONUS = 0, SGW = 0;")
rep("    if (getenv(\"SEAM_BONUS\")) BONUS = atoi(getenv(\"SEAM_BONUS\"));\n", "    if (getenv(\"SEAM_BONUS\")) BONUS = atoi(getenv(\"SEAM_BONUS\"));\n    if (getenv(\"SEAM_GW\")) SGW = atoi(getenv(\"SEAM_GW\"));\n")
