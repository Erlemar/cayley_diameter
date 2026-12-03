# The filter SEAM_FACTORS with a hash set instead of a loop over all windows for every seam (same result).
OLDF = ("        std::vector<Seam> keep; for (const Seam &s : seams) { bool ok = false;\n"
        "            for (const std::string &w : wins) { if (w.size() < 2 + s.let.size()) continue; int l0 = w[0] - 48, l1 = w[1] - 48; if (l1 != (s.hq - 1) * 3 + s.gq || l0 % 3 != s.ga) continue; if ((TT - (l0 / 3 + 1) > 3) != (s.wide != 0)) continue;\n"
        "                bool same = true; for (size_t i = 0; i < s.let.size(); i++) if (w[2 + i] - 48 != s.let[i]) { same = false; break; } if (same) { ok = true; break; } }\n"
        "            if (ok) keep.push_back(s); }\n")
NEWF = ("        std::unordered_set<std::string> wk; for (const std::string &w : wins) { if (w.size() < 3) continue; int l0 = w[0] - 48; std::string k; k += (char)(48 + l0 % 3); k += (char)(48 + ((TT - (l0 / 3 + 1) > 3) ? 1 : 0)); k += w[1];\n"
        "            for (size_t i = 2; i < w.size(); i++) { k += w[i]; wk.insert(k); } }\n"
        "        std::vector<Seam> keep; for (const Seam &s : seams) { std::string k; k += (char)(48 + s.ga); k += (char)(48 + (s.wide != 0 ? 1 : 0)); k += (char)(48 + (s.hq - 1) * 3 + s.gq); for (size_t i = 0; i < s.let.size(); i++) k += (char)(48 + s.let[i]);\n"
        "            if (wk.count(k)) keep.push_back(s); }\n")
rep(OLDF, NEWF)
if "#include <unordered_set>" not in s:
    rep("#include <vector>\n", "#include <vector>\n#include <unordered_set>\n")
