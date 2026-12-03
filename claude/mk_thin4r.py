"""Builds thin4r.cpp from thin4.cpp: the same stream game read RIGHTWARDS (new tokens at the right end).
A letter = a right-mover with code T - h, then its g gap left-movers.  A right-mover keeps the number f of
left-movers it still waits for (not read yet); finished tokens leave at the left end."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin4.cpp", encoding="utf-8").read()
def cut(a, b, new):
    global s
    i = s.index(a); j = s.index(b, i)
    s = s[:i] + new + s[j:]
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old)
    s = s.replace(old, new)
rep("struct Cfg { int n; unsigned char rk[16]; unsigned char ty[16]; int hprev; int rl; };   // rl = rank of the right-mover read last, 31 if it was dropped",
    "struct Cfg { int n; unsigned char rk[16]; unsigned char ty[16]; unsigned char fu[16]; int hprev; int gprev; };   // fu = left-movers a right-mover still waits for")
rep("static std::string keyof(const Cfg &c) { std::string s; s.push_back((char)c.n); s.push_back((char)c.hprev); s.push_back((char)c.rl); for (int i = 0; i < c.n; i++) s.push_back((char)(c.rk[i] | (c.ty[i] << 5))); return s; }",
    "static std::string keyof(const Cfg &c) { std::string s; s.push_back((char)c.n); s.push_back((char)c.hprev); s.push_back((char)c.gprev); for (int i = 0; i < c.n; i++) { s.push_back((char)(c.rk[i] | (c.ty[i] << 5))); s.push_back((char)c.fu[i]); } return s; }")
cut("static void normalize(", "static void expand(int id) {",
    "static void renorm(Cfg &c) {      // ranks 0..n-1 again after a token left\n"
    "    int n = c.n; std::vector<int> ord(n); for (int i = 0; i < n; i++) ord[i] = i;\n"
    "    std::sort(ord.begin(), ord.end(), [&](int x, int y) { return c.rk[x] < c.rk[y]; });\n"
    "    for (int r = 0; r < n; r++) c.rk[ord[r]] = (unsigned char)r;\n"
    "}\n"
    "static bool add_letter(const Cfg &c, int h, int g, Cfg &d) {\n"
    "    int code = TT - h; if (code < 0) return false;\n"
    "    int hp = c.hprev & 3;\n"
    "    if (hp && !(c.gprev <= h && h <= c.gprev + hp)) return false;       // tight: g_prev <= h <= g_prev + h_prev\n"
    "    if (c.n + 1 + g > 16) return false;\n"
    "    d = c;\n"
    "    // the right-mover: largest key of all\n"
    "    d.rk[d.n] = (unsigned char)d.n; d.ty[d.n] = 0; d.fu[d.n] = (unsigned char)code; d.n++;\n"
    "    for (int i = 0; i < g; i++) {\n"
    "        // a left-mover: below the right-movers that still wait, above everything else\n"
    "        int below = 0; for (int x = 0; x < d.n; x++) if (!(d.ty[x] == 0 && d.fu[x] >= 1)) below++;\n"
    "        for (int x = 0; x < d.n; x++) if (d.rk[x] >= below) d.rk[x]++;\n"
    "        d.rk[d.n] = (unsigned char)below; d.ty[d.n] = 1; d.fu[d.n] = 0; d.n++;\n"
    "        for (int x = 0; x < d.n; x++) if (d.ty[x] == 0 && d.fu[x] >= 1) d.fu[x]--;\n"
    "    }\n"
    "    d.hprev = h + 4 * (WORD.empty() ? 0 : ((c.hprev / 4 + 1) % (int)WORD.size())); d.gprev = g;\n"
    "    return true;\n"
    "}\n")
cut("    // a finished token at the right end is dropped at once", "    // moves\n",
    "    // a finished token at the left end leaves at once\n"
    "    if (c.n > 0 && c.rk[0] == 0 && (c.ty[0] == 1 || c.fu[0] == 0)) {\n"
    "        Cfg d = c; for (int i = 0; i + 1 < c.n; i++) { d.rk[i] = c.rk[i + 1]; d.ty[i] = c.ty[i + 1]; d.fu[i] = c.fu[i + 1]; } d.n = c.n - 1; renorm(d);\n"
    "        int nid = getid(d); dr_succ[id].push_back(nid);\n"
    "        for (int l = 0; l < 6; l++) let_succ[(size_t)id * 6 + l] = -3;\n"
    "        return;\n    }\n")
# moves: carry fu along with rk and ty
rep("{ Cfg d = c; unsigned char r0 = c.rk[p], t0 = c.ty[p]; for (int i = 0; i < 3; i++) { d.rk[p + i] = c.rk[p + i + 1]; d.ty[p + i] = c.ty[p + i + 1]; } d.rk[p + 3] = r0; d.ty[p + 3] = t0;",
    "{ Cfg d = c; unsigned char r0 = c.rk[p], t0 = c.ty[p], f0 = c.fu[p]; for (int i = 0; i < 3; i++) { d.rk[p + i] = c.rk[p + i + 1]; d.ty[p + i] = c.ty[p + i + 1]; d.fu[p + i] = c.fu[p + i + 1]; } d.rk[p + 3] = r0; d.ty[p + 3] = t0; d.fu[p + 3] = f0;")
rep("{ Cfg d = c; unsigned char r3 = c.rk[p + 3], t3 = c.ty[p + 3]; for (int i = 3; i >= 1; i--) { d.rk[p + i] = c.rk[p + i - 1]; d.ty[p + i] = c.ty[p + i - 1]; } d.rk[p] = r3; d.ty[p] = t3;",
    "{ Cfg d = c; unsigned char r3 = c.rk[p + 3], t3 = c.ty[p + 3], f3 = c.fu[p + 3]; for (int i = 3; i >= 1; i--) { d.rk[p + i] = c.rk[p + i - 1]; d.ty[p + i] = c.ty[p + i - 1]; d.fu[p + i] = c.fu[p + i - 1]; } d.rk[p] = r3; d.ty[p] = t3; d.fu[p] = f3;")
cut("    // drop\n", "    // letters\n", "")
rep("        if ((c.hprev & 3) && !(g <= (c.hprev & 3) && (c.hprev & 3) <= g + h)) { let_succ[(size_t)id * 6 + l] = -1; continue; }",
    "        if ((c.hprev & 3) && !(c.gprev <= h && h <= c.gprev + (c.hprev & 3))) { let_succ[(size_t)id * 6 + l] = -1; continue; }")
rep("Cfg c0; c0.n = 3; c0.hprev = 0; c0.rl = 31; for (int i = 0; i < 3; i++) { c0.rk[i] = (unsigned char)i; c0.ty[i] = 1; }",
    "Cfg c0; c0.n = 0; c0.hprev = 0; c0.gprev = 0; memset(c0.rk, 0, sizeof c0.rk); memset(c0.ty, 0, sizeof c0.ty); memset(c0.fu, 0, sizeof c0.fu);")
rep("// usage: thin4 CR", "// (thin4r: read rightwards; built by mk_thin4r.py)\n// usage: thin4r CR")
open(W + "thin4r.cpp", "w", encoding="utf-8").write(s)
print("written thin4r.cpp")
