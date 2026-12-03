"""Repairs mk_seamtest7.py (removes the broken seam-filter addition) and writes the seam filter as a separate patch
file that mk_seamtest7.py executes at its end."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
t = open(W + "mk_seamtest7.py", encoding="utf-8").read()
a = t.find("# optional: only the seams that occur at the second letter of a listed window")
if a >= 0:
    b = t.find("open(W + \"seamtest7.cpp\", \"w\", encoding=\"utf-8\").write(s)", a)
    assert b > a
    t = t[:a] + t[b:]
if "_patch_seamfilter.py" not in t:
    marker = "open(W + \"seamtest7.cpp\", \"w\", encoding=\"utf-8\").write(s)"
    assert t.count(marker) == 1
    t = t.replace(marker, "exec(open(W + \"_patch_seamfilter.py\", encoding=\"utf-8\").read())\n" + marker)
open(W + "mk_seamtest7.py", "w", encoding="utf-8").write(t)

OLD = '    printf("functions with at least one letter: %zu, seams %zu, threads %d%c", fns.size(), seams.size(), omp_get_max_threads(), 10); fflush(stdout);'
NEW = ('    if (getenv("SEAM_FACTORS")) { std::vector<std::string> wins; FILE *ff = fopen(getenv("SEAM_FACTORS"), "r"); char fb[64]; while (ff && fscanf(ff, "%63s", fb) == 1) wins.push_back(fb); if (ff) fclose(ff);\n'
       '        std::vector<Seam> keep; for (const Seam &s : seams) { bool ok = false;\n'
       '            for (const std::string &w : wins) { if (w.size() < 2 + s.let.size()) continue; int l0 = w[0] - 48, l1 = w[1] - 48; if (l1 != (s.hq - 1) * 3 + s.gq || l0 % 3 != s.ga) continue; if ((TT - (l0 / 3 + 1) > 3) != (s.wide != 0)) continue;\n'
       '                bool same = true; for (size_t i = 0; i < s.let.size(); i++) if (w[2 + i] - 48 != s.let[i]) { same = false; break; } if (same) { ok = true; break; } }\n'
       '            if (ok) keep.push_back(s); }\n'
       '        seams.swap(keep); }\n' + OLD)
patch = ("# optional: only the seams that occur at the second letter of a listed window (SEAM_FACTORS, windows in ring order)\n"
         "rep(" + repr(OLD) + ",\n    " + repr(NEW) + ")\n")
open(W + "_patch_seamfilter.py", "w", encoding="utf-8").write(patch)
print("mk_seamtest7.py repaired; seam filter in _patch_seamfilter.py")
