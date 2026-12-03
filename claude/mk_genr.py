# makes profauto10g.cpp from profauto10.cpp: with PROF_GENR=1 the order of the right-movers of a state is a general
# permutation (4 bits per row: identity of the right-mover at place i, xor i; low 48 bits of the code), in place of at
# most two entries (swap or 3-rotation).  The entries of the left-movers move to bits 48..63.  PROF_DIRT then bounds
# the number of same-type inversions.  Without PROF_GENR nothing changes.
import os
D = os.path.dirname(os.path.abspath(__file__))
s = open(os.path.join(D, "profauto10.cpp"), encoding="utf-8").read()
def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a)
    s = s.replace(a, b)
# helper after dapply
rep("// deviation entries of a sequence of identities",
    "static int GENR = 0;\n"
    "static bool dapply_all(int *a, const int *posR, int nR, const int *posL, int nL, u64 dc) {\n"
    "    if (!GENR) { for (int t = 0; t < 2; t++) { int e = (int)((dc >> (8 * t)) & 255); if (!e) continue; if (!((e >> 7) ? dapply(a, posL, nL, e) : dapply(a, posR, nR, e))) return false; } return true; }\n"
    "    u64 rc = dc & 0xFFFFFFFFFFFFULL;\n"
    "    if (rc) { int o[16]; for (int i = 0; i < nR && i < 16; i++) o[i] = a[posR[i]];\n"
    "        for (int i = 0; i < 12; i++) { int id = (int)((rc >> (4 * i)) & 15) ^ i; if (i >= nR) { if (id != i) return false; continue; } if (id >= nR) return false; a[posR[i]] = o[id]; } }\n"
    "    for (int t = 0; t < 2; t++) { int e = (int)((dc >> (48 + 8 * t)) & 255); if (!e) continue; if (!dapply(a, posL, nL, e)) return false; }\n"
    "    return true; }\n"
    "// deviation entries of a sequence of identities")
# classify
rep("int ent[2], nent = 0; int i1 = ddecode(idR, nR, 0, ent, nent); if (i1 < 0) return false;",
    "int ent[2], nent = 0; int i1; u64 rcode = 0; if (GENR) { if (nR > 12) return false; i1 = 0; for (int x = 0; x < nR; x++) { for (int y = x + 1; y < nR; y++) if (idR[x] > idR[y]) i1++; rcode |= (u64)(idR[x] ^ x) << (4 * x); } } else i1 = ddecode(idR, nR, 0, ent, nent); if (i1 < 0) return false;")
rep("    dc = dpack(nent > 0 ? ent[0] : 0, nent > 1 ? ent[1] : 0); return true; }",
    "    dc = dpack(nent > 0 ? ent[0] : 0, nent > 1 ? ent[1] : 0); if (GENR) dc = rcode | (dc << 48); return true; }")
# gadgets2: cache key and start arrangement
rep("key += (char)(1 + ((dc >> 8) & 255));", "key += (char)(1 + ((dc >> 8) & 255)); if (GENR) for (int t = 2; t < 8; t++) key += (char)(1 + ((dc >> (8 * t)) & 255));")
rep("        for (int t = 0; t < 2; t++) { int e = (int)((dc >> (8 * t)) & 255); if (!e) continue; if (!((e >> 7) ? dapply(a0, posL, nL, e) : dapply(a0, posR, nR, e))) return finish(); } }",
    "        if (!dapply_all(a0, posR, nR, posL, nL, dc)) return finish(); }")
# dropok
rep("for (int k = 0; k < rr; k++) NL2 = std::max(NL2, z.G[k] + z.c[k]); }\n",
    "for (int k = 0; k < rr; k++) NL2 = std::max(NL2, z.G[k] + z.c[k]); }\n"
    "    if (GENR) { for (int i = rr; i < 12; i++) if ((dc >> (4 * i)) & 15) return false;\n"
    "        for (int t = 0; t < 2; t++) { int e = (int)((dc >> (48 + 8 * t)) & 255); if (!e) continue; int x = (e >> 2) & 31, top = x + ((e & 3) == 1 ? 1 : 2); if (top >= NL2) return false; }\n"
    "        return true; }\n")
# step
rep("bool okk = true; for (int t = 0; t < 2; t++) { int en = (int)((dco >> (8 * t)) & 255); if (!en) continue; if (!((en >> 7) ? dapply(ao, posL, nL, en) : dapply(ao, posR, nR, en))) okk = false; } if (!okk) continue; }",
    "if (!dapply_all(ao, posR, nR, posL, nL, dco)) continue; }")
rep("    if (getenv(\"PROF_XCRED\")) XCRED = atoi(getenv(\"PROF_XCRED\"));",
    "    if (getenv(\"PROF_XCRED\")) XCRED = atoi(getenv(\"PROF_XCRED\"));\n    if (getenv(\"PROF_GENR\")) GENR = atoi(getenv(\"PROF_GENR\"));")
open(os.path.join(D, "profauto10g.cpp"), "w", encoding="utf-8", newline="\n").write(s)
print("ok")
