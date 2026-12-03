"""Builds lapxdfa2.cpp from lapxdfa.cpp:
  * a right-mover that entered with need 1 and was never in a jump of type (a) is marked (need state 3);
    two such right-movers that are the two rightmost of the list, in natural order, may leave the list together
    as a deferred pair (Lemma 18 sorts them in the final sweep);
  * the universal seams are filtered: only factors that contain no shorter universal seam are written.
"""
BS = chr(92)
src = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/lapxdfa.cpp"
dst = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/lapxdfa2.cpp"
s = open(src, encoding="utf-8").read()


def rep(old, new, count=1):
    global s
    assert s.count(old) >= 1, old
    if count == 1:
        assert s.count(old) == 1, (s.count(old), old)
    s = s.replace(old, new)


rep("static inline int tnu(unsigned char t) { return (t - 1) % 3; }\n"
    "static inline int tage(unsigned char t) { return ((t - 1) / 3) % 3; }\n"
    "static inline int tjc(unsigned char t) { return (t - 1) / 9; }\n"
    "static inline unsigned char mk(int nu, int age, int jc) { return (unsigned char)(1 + nu + 3 * age + 9 * jc); }",
    "// right-mover token: 1 + nu + 4 * age + 12 * jumps; nu = 0, 1, 2: need; nu = 3: need 1 and never in a jump of type (a)\n"
    "static inline int tnu(unsigned char t) { return (t - 1) % 4; }\n"
    "static inline int tneed(unsigned char t) { int v = (t - 1) % 4; return v == 3 ? 1 : v; }\n"
    "static inline int tage(unsigned char t) { return ((t - 1) / 4) % 3; }\n"
    "static inline int tjc(unsigned char t) { return (t - 1) / 12; }\n"
    "static inline unsigned char mk(int nu, int age, int jc) { return (unsigned char)(1 + nu + 4 * age + 12 * jc); }\n"
    "static int DEFER = 1;")
# jumps
rep("            if (tnu(x) == 0 || tnu(u) == 0) continue;\n"
    "            w[which] = mk(tnu(u) - 1, tage(u), tjc(u)); nx--;",
    "            if (tneed(x) == 0 || tneed(u) == 0) continue;\n"
    "            w[which] = mk(tneed(u) - 1, tage(u), tjc(u)); nx = tneed(x) - 1;")
# accepting
rep("else { if (tnu(t)) return false; run = 0; } }\n    return pk;", "else { if (tneed(t)) return false; run = 0; } }\n    return pk;")
# drop in moves
rep("    int last = -1; for (int i = 0; i < len; i++) if (c[i]) last = i;\n"
    "    if (last >= 0 && tnu((unsigned char)c[last]) == 0) {\n"
    "        int tail = len - 1 - last; int pk1 = pk0 | (tail >= 3 ? 1 : 0);\n"
    "        Cfg d = c.substr(0, last); d.push_back((char)(m | (pk1 << 3))); if (normalize(d)) out.push_back(d);\n"
    "    }",
    "    int last = -1, prev = -1; for (int i = 0; i < len; i++) if (c[i]) { prev = last; last = i; }\n"
    "    if (last >= 0 && tneed((unsigned char)c[last]) == 0) {\n"
    "        int tail = len - 1 - last; int pk1 = pk0 | (tail >= 3 ? 1 : 0);\n"
    "        Cfg d = c.substr(0, last); d.push_back((char)(m | (pk1 << 3))); if (normalize(d)) out.push_back(d);\n"
    "    }\n"
    "    // deferred pair: the two rightmost right-movers, both marked, in natural order\n"
    "    if (DEFER && prev >= 0 && tnu((unsigned char)c[last]) == 3 && tnu((unsigned char)c[prev]) == 3 && tage((unsigned char)c[prev]) > tage((unsigned char)c[last])) {\n"
    "        int tail = len - 1 - last, between = last - prev - 1; int pk1 = pk0 | ((tail >= 3 || between >= 3) ? 1 : 0);\n"
    "        Cfg d = c.substr(0, prev); d.push_back((char)(m | (pk1 << 3))); if (normalize(d)) out.push_back(d);\n"
    "    }")
# real letters enter marked when h = 1
rep("if (add_tok(cx, h, g, j, 0, dd)) ns.push_back(get_id(dd));", "if (add_tok(cx, h == 1 ? 3 : 2, g, j, 0, dd)) ns.push_back(get_id(dd));")
# gadget
rep("if (t && tnu(t)) { first = i; break; } }", "if (t && tneed(t)) { first = i; break; } }")
rep("vl.push_back(tnu(t) + 3 * tail + 48 * tjc(t)); tail = 0;", "vl.push_back(tneed(t) + 3 * tail + 48 * tjc(t)); tail = 0;")
rep("S t = s; std::string d; d.push_back((char)mk(h, s.nread, s.m - j));", "S t = s; std::string d; d.push_back((char)mk(h == 1 ? 3 : 2, s.nread, s.m - j));")
# options
rep("    const char *dumpfile = argc > 12 ? argv[12] : nullptr;", "    const char *dumpfile = argc > 12 ? argv[12] : nullptr;\n    if (argc > 13) DEFER = atoi(argv[13]);")
rep("// usage: lapxdfa K MCAP JMAX LUmax LSmax outfile [LMAX=16] [GAD=1] [scan_a=0] [scan_b=-1] [maxprint=0] [dumpfile]",
    "// usage: lapxdfa2 K MCAP JMAX LUmax LSmax outfile [LMAX=16] [GAD=1] [scan_a=0] [scan_b=-1] [maxprint=0] [dumpfile] [DEFER=1]\n"
    "//   DEFER 1: two consecutive right-movers that entered with need 1 and were never in a jump of type (a) may leave\n"
    "//   the list together (a deferred pair of Lemma 18).  Only seams that contain no shorter seam are written.")
# minimal factors: collect, filter, write
rep("        FILE *fo = fopen(outfile, \"w\");\n", "        FILE *fo = fopen(outfile, \"w\");\n        struct Fac { unsigned long long code; unsigned char len, ls; };\n        std::vector<Fac> facs;\n")
rep("if (univ) { s2.first++; if (fo) { for (int l : f) fprintf(fo, \"%d\", l); fprintf(fo, \" %d" + BS + "n\", LS); } }",
    "if (univ) { s2.first++; unsigned long long cd = 0; for (int l : f) cd = cd * 6 + l; Fac fc; fc.code = cd; fc.len = (unsigned char)f.size(); fc.ls = (unsigned char)LS; facs.push_back(fc); }")
rep("        if (fo) fclose(fo);\n        for (auto &kv : stat)",
    "        // keep the factors that contain no shorter universal seam\n"
    "        std::sort(facs.begin(), facs.end(), [](const Fac &a, const Fac &b) { if (a.len != b.len) return a.len < b.len; return a.code < b.code; });\n"
    "        { int maxl = 0; for (auto &fc : facs) if (fc.len > maxl) maxl = fc.len;\n"
    "          std::vector<std::set<unsigned long long> > mins(maxl + 1); long long kept = 0; std::vector<unsigned long long> p6(maxl + 2, 1); for (int i = 1; i <= maxl + 1; i++) p6[i] = p6[i - 1] * 6;\n"
    "          unsigned long long lastcode = ~0ULL; int lastlen = -1;\n"
    "          for (auto &fc : facs) {\n"
    "              if (fc.code == lastcode && fc.len == lastlen) continue;      // the same factor with another cut\n"
    "              lastcode = fc.code; lastlen = fc.len;\n"
    "              bool has = false;\n"
    "              for (int l = 1; l < fc.len && !has; l++) { if (mins[l].empty()) continue; for (int st = 0; st + l <= fc.len && !has; st++) { unsigned long long sub = (fc.code / p6[fc.len - st - l]) % p6[l]; if (mins[l].count(sub)) has = true; } }\n"
    "              if (has) continue;\n"
    "              mins[fc.len].insert(fc.code); kept++;\n"
    "              if (fo) { std::string w; unsigned long long cd = fc.code; for (int i = 0; i < fc.len; i++) { w.push_back((char)(48 + cd % 6)); cd /= 6; } std::reverse(w.begin(), w.end()); fprintf(fo, \"%s %d" + BS + "n\", w.c_str(), (int)fc.ls); }\n"
    "          }\n"
    "          printf(\"universal seams found %zu, written (containing no shorter one) %lld" + BS + "n\", facs.size(), kept); }\n"
    "        if (fo) fclose(fo);\n        for (auto &kv : stat)")
open(dst, "w", encoding="utf-8").write(s)
print("written", dst)
