# SEAM_RHO=mask: only the seams whose retyped right-mover rho* has a letter in the mask (bit = digit of the letter).
# SEAM_OFF=mask: only the seams with an offset of lambda* in the mask.
OLDP = '    printf("functions with at least one letter: %zu, seams %zu, threads %d%c", fns.size(), seams.size(), omp_get_max_threads(), 10); fflush(stdout);'
assert s.count(OLDP) == 1, s.count(OLDP)
NEWP = ('    if (getenv("SEAM_RHO") || getenv("SEAM_OFF")) { int rm = getenv("SEAM_RHO") ? atoi(getenv("SEAM_RHO")) : -1, om = getenv("SEAM_OFF") ? atoi(getenv("SEAM_OFF")) : -1;\n'
        '        std::vector<Seam> keep; for (const Seam &sm : seams) { int dg = (sm.hq - 1) * 3 + sm.gq; if (((rm >> dg) & 1) && ((om >> sm.off) & 1)) keep.push_back(sm); } seams.swap(keep); }\n' + OLDP)
s = s.replace(OLDP, NEWP)
