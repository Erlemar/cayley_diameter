# Functions with an empty context (searches with PROF_MINDEP=0 keep them): they are tested against every seam, with
# their states without rows and their front values of two letters.
rep("            if (f.ctx.size() >= 1) { std::sort(f.prof.begin(), f.prof.end(),", "            { std::sort(f.prof.begin(), f.prof.end(),")
rep("            if (!(gK <= rowh[0] && rowh[0] <= gK + hK)) continue;", "            if (d >= 1 && !(gK <= rowh[0] && rowh[0] <= gK + hK)) continue;")
rep("            if (gK1 == 0 && gK == 0 && hK1 == hK && hK == rowh[0]) continue;", "            if (d >= 1 && gK1 == 0 && gK == 0 && hK1 == hK && hK == rowh[0]) continue;")
rep("            if (res < 0) {      // (c): the newest row of the function is the row y of a pending value", "            if (res < 0 && d >= 1) {      // (c): the newest row of the function is the row y of a pending value")
rep("functions with at least one letter: %zu, seams %zu", "functions: %zu, seams %zu")
