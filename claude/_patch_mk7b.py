W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
t = open(W + "mk_seamtest7.py", encoding="utf-8").read()
marker = "open(W + \"seamtest7.cpp\", \"w\", encoding=\"utf-8\").write(s)"
add = ("# optional: only the seams that occur at the second letter of a listed window (SEAM_FACTORS, windows in ring order)\n"
       "rep(\"    printf(\\\"functions with at least one letter: %zu, seams %zu, threads %d%c\\\", fns.size(), seams.size(), omp_get_max_threads(), 10); fflush(stdout);\",\n"
       "    \"    if (getenv(\\\"SEAM_FACTORS\\\")) { std::vector<std::string> wins; FILE *ff = fopen(getenv(\\\"SEAM_FACTORS\\\"), \\\"r\\\"); char fb[64]; while (ff && fscanf(ff, \\\"%63s\\\", fb) == 1) wins.push_back(fb); if (ff) fclose(ff);\n\"\n"
       "    \"        std::vector<Seam> keep; for (const Seam &s : seams) { bool ok = false; for (const std::string &w : wins) { if (w.size() < 2 + s.let.size()) continue; int l0 = w[0] - 48, l1 = w[1] - 48; if (l1 != (s.hq - 1) * 3 + s.gq || l0 % 3 != s.ga) continue; if ((TT - (l0 / 3 + 1) > 3) != (s.wide != 0)) continue; bool same = true; for (size_t i = 0; i < s.let.size(); i++) if (w[2 + i] - 48 != s.let[i]) { same = false; break; } if (same) { ok = true; break; } } if (ok) keep.push_back(s); }\n\"\n"
       "    \"        seams.swap(keep); }\n\"\n"
       "    \"    printf(\\\"functions with at least one letter: %zu, seams %zu, threads %d%c\\\", fns.size(), seams.size(), omp_get_max_threads(), 10); fflush(stdout);\")\n")
assert t.count(marker) == 1
if "SEAM_FACTORS" not in t:
    t = t.replace(marker, add + marker)
    open(W + "mk_seamtest7.py", "w", encoding="utf-8").write(t)
    print("mk_seamtest7.py: seam filter")
