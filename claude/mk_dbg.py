# makes profauto10dbg.cpp: profauto10.cpp with the reason printed for every state dropped in step() (env PROF_DBG=1)
import os
D = os.path.dirname(os.path.abspath(__file__))
s = open(os.path.join(D, "profauto10.cpp"), encoding="utf-8").read()
def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a)
    s = s.replace(a, b)
DB = 'if (getenv("PROF_DBG")) { fprintf(stderr, "drop %s: letter %d, rows %d, credit %d, p", "{R}", l, r, (int)e.second); for (int i_ = 0; i_ < r; i_++) fprintf(stderr, " %d/%d", p[i_], tr[i_]); fprintf(stderr, "%c", 10); } '
def d(R): return DB.replace("{R}", R)
rep("        if (r + 1 > RMAX || r + 1 > n) continue;", "        if (r + 1 > RMAX || r + 1 > n) { " + d("rows") + "continue; }")
rep("        if (r >= 1 && tr[0] >= 0 && LC(l) - LG(l) > tr[0]) continue;", "        if (r >= 1 && tr[0] >= 0 && LC(l) - LG(l) > tr[0]) { " + d("truncroom") + "continue; }")
rep("if (z.NL + r + 1 > TW || z.NL + r + 1 > 24) continue;", "if (z.NL + r + 1 > TW || z.NL + r + 1 > 24) { " + d("zone") + "continue; }")
rep("            if (!room) continue;", "            if (!room) { " + d("wall") + "continue; }")
rep("if (mo != zo.NL + r) continue;", "if (mo != zo.NL + r) { " + d("build") + "continue; }")
rep("if (!okk) continue; }", "if (!okk) { " + d("dirt") + "continue; } }")
rep("            if (ms != z.NL + r + 1) continue;", "            if (ms != z.NL + r + 1) { " + d("count") + "continue; }")
rep("if (!classify(z, bb, ms, tyr, rowofrank, lidx, pp, dc2)) continue;", "if (!classify(z, bb, ms, tyr, rowofrank, lidx, pp, dc2)) { " + d("classify") + "continue; }")
open(os.path.join(D, "profauto10dbg.cpp"), "w", encoding="utf-8", newline="\n").write(s)
print("ok")
# second pass: reason of a failed classification
s = open(os.path.join(D, "profauto10dbg.cpp"), encoding="utf-8").read()
rep("static bool classify(const Zone &z,", "static thread_local int CLR = 0;\nstatic bool classify(const Zone &z,")
rep("else { if (rk < ll) return false; idR[nR++]", "else { if (rk < ll) { CLR = 1; return false; } idR[nR++]")
rep("int i1 = ddecode(idR, nR, 0, ent, nent); if (i1 < 0) return false; int i2 = ddecode(idL, nL, 1, ent, nent); if (i2 < 0) return false; if (i1 + i2 > DIRT) return false;",
    "int i1 = ddecode(idR, nR, 0, ent, nent); if (i1 < 0) { CLR = 2; return false; } int i2 = ddecode(idL, nL, 1, ent, nent); if (i2 < 0) { CLR = 3; return false; } if (i1 + i2 > DIRT) { CLR = 4; return false; }")
rep("if (v < 0 || v > z.c[row]) return false; pp[row]", "if (v < 0 || v > z.c[row]) { CLR = 5; return false; } pp[row]")
rep('fprintf(stderr, "drop %s: letter %d, rows %d, credit %d, p", "classify", l, r, (int)e.second);',
    'fprintf(stderr, "drop classify%d: letter %d, rows %d, credit %d, seq", CLR, l, r, (int)e.second); for (int i_ = 0; i_ < ms; i_++) fprintf(stderr, " %c%d", seqT[i_] ? 76 : 82, seqI[i_]); fprintf(stderr, " ; ord"); for (int i_ = 0; i_ <= r; i_++) fprintf(stderr, " %d", z.ord[i_]); fprintf(stderr, " ; G+c"); for (int i_ = 0; i_ <= r; i_++) fprintf(stderr, " %d+%d", z.G[i_], z.c[i_]); fprintf(stderr, " ; p");')
open(os.path.join(D, "profauto10dbg.cpp"), "w", encoding="utf-8", newline="\n").write(s)
print("ok2")
