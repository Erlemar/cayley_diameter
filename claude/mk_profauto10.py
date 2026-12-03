"""profauto10.cpp = profauto9x.cpp with two switches.

PROF_CROSS=1: words in which a right-mover overtakes its right neighbour(s) (same-type crossing) are read.
  The target order of the right-movers is the order of their keys 64 (G + c) + 1 + k, not the order of the rows.
  * a state is clean when the right-movers stand in the order of the keys; a pair that still has to cross is an
    open pair (a deviation entry), so PROF_DIRT >= 1 is needed (2 for a row that overtakes two rows);
  * the fresh arrangement after a letter is built token by token and classified;
  * complete rows leave the zone only as a suffix all of whose keys are larger than every key that stays (no row
    that stays ends beyond a row that leaves: the tokens of the zone stay contiguous);
  * fronts never see a crossing (the plain gadget search rejects such zones); a new row may not end beyond a
    truncated row or a wall.  Walls (truncation code 5: full length, may not be overtaken): rows launched at full
    length, rows that overtake, and rows read next to a truncated row or wall whose end is within OVMAX of it.
PROF_CROSS=2: the same machinery, but only the old words (regression test: must reproduce PROF_CROSS=0).
PROF_FRONTSAFE=1: audit switch.  The moves of a front (paths_from) may not touch a token on the left of the row x.
"""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto9x.cpp", encoding="utf-8").read()


def rep(old, new, cnt=1, first=False):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:120])
    s = s.replace(old, new, 1) if first else s.replace(old, new)


# globals
rep("static const int NL = 9;", "static int CROSS = 0, FRONTSAFE = 0, OVMAX = 1;\nstatic const int NL = 9;")
# zone: key order
rep("struct Zone { int r; int c[12], g[12], G[12]; int NL; };",
    "struct Zone { int r; int c[12], g[12], G[12]; int NL; int ord[12], inv[12]; };\n"
    "static inline int zkey(const Zone &z, int k) { return 64 * (z.G[k] + z.c[k]) + 1 + k; }")
rep("z.NL = z.r ? z.G[z.r - 1] + std::max(z.c[z.r - 1], 0) : 0; }",
    "z.NL = z.r ? z.G[z.r - 1] + std::max(z.c[z.r - 1], 0) : 0;\n"
    "    for (int k = 0; k < z.r; k++) z.ord[k] = z.inv[k] = k;\n"
    "    if (CROSS) { for (int k = 0; k < z.r; k++) z.NL = std::max(z.NL, z.G[k] + std::max(z.c[k], 0));\n"
    "        for (int i = 1; i < z.r; i++) { int v = z.ord[i], j = i; while (j > 0 && zkey(z, z.ord[j - 1]) > zkey(z, v)) { z.ord[j] = z.ord[j - 1]; j--; } z.ord[j] = v; }\n"
    "        for (int t = 0; t < z.r; t++) z.inv[z.ord[t]] = t; } }")
# build: rows in one slot stand in the order of the keys
rep("        for (int k = 0; k < r; k++) if (z.G[k] + p[k] == j) { keyf[m] = 64 * (z.G[k] + z.c[k]) + 1 + k; ty[m] = 0; row[m] = k; m++; }",
    "        for (int t = 0; t < r; t++) { int k = z.ord[t]; if (z.G[k] + p[k] == j) { keyf[m] = 64 * (z.G[k] + z.c[k]) + 1 + k; ty[m] = 0; row[m] = k; m++; } }")
# plain gadget search: the audit switch
rep("static const std::vector<Edge> &gadgets(const Zone &z, const int *p) {", "static const std::vector<Edge> &gadgets(const Zone &z, const int *p, bool safe = false) {")
rep("std::string key; key.reserve(3 * z.r); for (int k = 0; k < z.r; k++) { key += (char)(48 + z.c[k]); key += (char)(48 + z.g[k]); key += (char)(48 + p[k]); }\n    { const std::vector<Edge> *hit",
    "std::string key; key.reserve(3 * z.r + 1); for (int k = 0; k < z.r; k++) { key += (char)(48 + z.c[k]); key += (char)(48 + z.g[k]); key += (char)(48 + p[k]); } if (safe) key += (char)33;\n    { const std::vector<Edge> *hit")
rep("int a[48]; memcpy(a, layer[t].data(), sizeof(int) * m); int slo = layer[t][m], shi = layer[t][m + 1];",
    "int a[48]; memcpy(a, layer[t].data(), sizeof(int) * m); int slo = layer[t][m], shi = layer[t][m + 1];\n"
    "            int pos0 = 0; if (safe) { for (int i = 0; i < m; i++) if (tyr[a[i]] == 0 && rowofrank[a[i]] == 0) { pos0 = i; break; } }")
rep("            for (int q = 0; q + 3 < m; q++) for (int dir = 0; dir < 2; dir++) {\n                if (CONN >= 0",
    "            for (int q = pos0; q + 3 < m; q++) for (int dir = 0; dir < 2; dir++) {\n                if (CONN >= 0", cnt=2, first=True)
rep("    if (!MACRO.empty()) { char ts[48]; for (int i = 0; i < m; i++) ts[i] = tyr[a0[i]] == 0 ? 49 : 48;\n        for (int w = 2; w <= MACW && w <= m; w++) for (int o = 0; o + w <= m; o++) {",
    "    if (!MACRO.empty()) { char ts[48]; for (int i = 0; i < m; i++) ts[i] = tyr[a0[i]] == 0 ? 49 : 48;\n"
    "        int pos00 = 0; if (safe) { for (int i = 0; i < m; i++) if (tyr[a0[i]] == 0 && rowofrank[a0[i]] == 0) { pos00 = i; break; } }\n"
    "        for (int w = 2; w <= MACW && w <= m; w++) for (int o = pos00; o + w <= m; o++) {")
rep("        int p[12]; for (int k = 0; k < z.r; k++) p[k] = s[k] - 48;\n        const std::vector<Edge> &ed = gadgets(z, p);",
    "        int p[12]; for (int k = 0; k < z.r; k++) p[k] = s[k] - 48;\n        const std::vector<Edge> &ed = gadgets(z, p, FRONTSAFE != 0);")
# classify: identities and progress in the order of the keys
rep("idR[nR++] = rowofrank[rk]; } }", "idR[nR++] = z.inv[rowofrank[rk]]; } }")
rep("else { int v = cl - z.G[kk]; if (v < 0 || v > z.c[kk]) return false; pp[kk] = (char)(48 + v); kk++; } }",
    "else { int row = z.ord[kk]; int v = cl - z.G[row]; if (v < 0 || v > z.c[row]) return false; pp[row] = (char)(48 + v); kk++; } }")
# gadgets2: consistency in the order of the keys
old = "    for (int k = 0; k + 1 < r; k++) { if (z.G[k] + p[k] > z.G[k + 1] + p[k + 1] || z.G[k] + z.c[k] > z.G[k + 1] + z.c[k + 1]) return finish(); }"
rep(old, "    if (!CROSS) {" + old.strip() + " }\n"
    "    else { for (int t = 0; t + 1 < r; t++) { int k1 = z.ord[t], k2 = z.ord[t + 1]; if (z.G[k1] + p[k1] > z.G[k2] + p[k2]) return finish(); } }")
# dropping rows
rep("int NL2 = rr > 0 ? z.G[rr - 1] + z.c[rr - 1] : 0;",
    "int NL2 = rr > 0 ? z.G[rr - 1] + z.c[rr - 1] : 0; if (CROSS) { NL2 = 0; for (int k = 0; k < rr; k++) NL2 = std::max(NL2, z.G[k] + z.c[k]); }")
old = "int rr = r; while (rr > 0 && q[rr - 1] == z.c[rr - 1] && !(rr == 1 && tr[0] >= 0) && dropok(z, rr - 1, e.d)) rr--;"
rep(old, "int rr = r; if (!CROSS) { while (rr > 0 && q[rr - 1] == z.c[rr - 1] && !(rr == 1 && tr[0] >= 0) && dropok(z, rr - 1, e.d)) rr--; }\n"
    "                else { int mk = 1 << 30; for (int cand = r - 1; cand >= 0; cand--) { if (q[cand] != z.c[cand] || (cand == 0 && tr[0] >= 0)) break; mk = std::min(mk, zkey(z, cand));\n"
    "                        bool okd = true; for (int k2 = 0; k2 < cand; k2++) if (zkey(z, k2) > mk) { okd = false; break; } if (okd && dropok(z, cand, e.d)) rr = cand; } }")
# walls: truncation code 5 is a row of full length
rep("z.c[k] = tr[k] >= 0 ? tr[k] : LC(ctx[k]); } set_zone(z); }", "z.c[k] = (tr[k] >= 0 && tr[k] < 5) ? tr[k] : LC(ctx[k]); } set_zone(z); }")
rep("z.c[2 + i] = tr[i] >= 0 ? tr[i] : LC(ctx[i]); }", "z.c[2 + i] = (tr[i] >= 0 && tr[i] < 5) ? tr[i] : LC(ctx[i]); }")
rep("sc -= (tr[i] >= 0 ? tr[i] : LC(ctx[i])) - p[i];", "sc -= ((tr[i] >= 0 && tr[i] < 5) ? tr[i] : LC(ctx[i])) - p[i];")
rep("if (a == LC(l)) t2[0] = -1; if (b == LC(ctx0[0])) t2[1] = -1;", "if (a == LC(l)) t2[0] = CROSS == 1 ? 5 : -1; if (b == LC(ctx0[0])) t2[1] = CROSS == 1 ? 5 : -1;")
# the words
rep("int hp = LH(ctx[0]); if (!(g <= hp && hp <= g + h)) return false;", "int hp = LH(ctx[0]); if (!(g <= hp && (hp <= g + h || CROSS == 1))) return false;")
# reading a letter
old = "        u64 dsh = 0; if (dirtof(e.first) && !dshift(dirtof(e.first), LG(l), dsh)) continue;\n"
new = r"""        u64 dsh = 0;
        if (!CROSS) { if (dirtof(e.first) && !dshift(dirtof(e.first), LG(l), dsh)) continue; }
        else {
            // rows beyond which the new row may not end: truncated rows and walls
            bool room = true, mark = false; int endl = LC(l);
            { int cum = LG(l); for (int i = 0; i < r; i++) { if (tr[i] >= 0) { int lim = cum + (tr[i] < 5 ? tr[i] : LC(ctx0[i])); if (endl > lim) { room = false; break; } if (i == 0 && endl + OVMAX > lim) mark = true; } cum += LG(ctx0[i]); } }
            if (!room) continue;
            for (int i = 1; i <= r; i++) if (zkey(z, i) < zkey(z, 0)) mark = true;      // the new row overtakes
            if (CROSS == 1 && mark) t2[0] = 5;
            // the fresh arrangement, token by token (type, identity in the new zone), and its classification
            int seqT[48], seqI[48], ms = 0, oNL = 0; seqT[ms] = 0; seqI[ms] = 0; ms++;
            for (int j = 1; j <= LG(l); j++) { seqT[ms] = 1; seqI[ms] = j; ms++; }
            if (r > 0) { Zone zo; zone_of(ctx0.data(), r, tr, zo); oNL = zo.NL; int ao[48], tyo[48], rro[48]; int mo = build(zo, p, ao, tyo, rro); if (mo != zo.NL + r) continue;
                int lix[48]; { int c = 0; for (int rk = 0; rk < mo; rk++) lix[rk] = tyo[rk] == 1 ? ++c : 0; }
                u64 dco = dirtof(e.first); if (dco) { int posR[16], posL[32], nR = 0, nL = 0; for (int i = 0; i < mo; i++) { if (tyo[ao[i]] == 0) posR[nR++] = i; else posL[nL++] = i; }
                    bool okk = true; for (int t = 0; t < 2; t++) { int en = (int)((dco >> (8 * t)) & 255); if (!en) continue; if (!((en >> 7) ? dapply(ao, posL, nL, en) : dapply(ao, posR, nR, en))) okk = false; } if (!okk) continue; }
                for (int i = 0; i < mo; i++) { int rk = ao[i]; if (tyo[rk] == 1) { seqT[ms] = 1; seqI[ms] = lix[rk] + LG(l); } else { seqT[ms] = 0; seqI[ms] = rro[rk] + 1; } ms++; } }
            for (int j = LG(l) + oNL + 1; j <= z.NL; j++) { seqT[ms] = 1; seqI[ms] = j; ms++; }
            if (ms != z.NL + r + 1) continue;
            int tyr[48], rowofrank[48], lidx[48], bb[48];
            auto rankL = [&](int j) { int c = j - 1; for (int k2 = 0; k2 <= r; k2++) if (zkey(z, k2) < 64 * j) c++; return c; };
            auto rankR = [&](int k1) { int c = std::min(z.NL, z.G[k1] + z.c[k1]); for (int k2 = 0; k2 <= r; k2++) if (zkey(z, k2) < zkey(z, k1)) c++; return c; };
            for (int j = 1; j <= z.NL; j++) tyr[rankL(j)] = 1;
            for (int k1 = 0; k1 <= r; k1++) { int rk = rankR(k1); tyr[rk] = 0; rowofrank[rk] = k1; }
            { int c = 0; for (int rk = 0; rk < ms; rk++) lidx[rk] = tyr[rk] == 1 ? c++ : -1; }
            for (int i = 0; i < ms; i++) bb[i] = seqT[i] ? rankL(seqI[i]) : rankR(seqI[i]);
            char pp[12]; u64 dc2 = 0; if (!classify(z, bb, ms, tyr, rowofrank, lidx, pp, dc2)) continue;
            for (int i = 0; i <= r; i++) q[i] = pp[i] - 48;
            dsh = dc2; }
"""
rep(old, new)
# a complete row that has left the zone comes back when the new row overtakes it
old = "    for (auto &e : *src) { int p[12], tr[12]; int r = sunkey(e.first, p, tr); if (r + 1 > RMAX || r + 1 > n) continue;"
rep(old, "    for (auto &e : *src) { int p[12], tr[12]; int r = sunkey(e.first, p, tr);\n"
    "        if (CROSS) { int rx = r, cum = LG(l); for (int i = 0; i < n0 && i < RMAX; i++) { int ci = (i < r && tr[i] >= 0 && tr[i] < 5) ? tr[i] : LC(ctx0[i]); if (cum + ci < LC(l) && i + 1 > rx) rx = i + 1; cum += LG(ctx0[i]); if (cum >= LC(l)) break; }\n"
    "            for (int i = r; i < rx; i++) { p[i] = LC(ctx0[i]); tr[i] = -1; } r = rx; }\n"
    "        if (r + 1 > RMAX || r + 1 > n) continue;")
# PROF_BLOCKS=1: three neighbouring right-movers with equal skip and no left-mover between them are admitted
rep("    if (nctx >= 2) { int g0 = LG(ctx[0]), h0 = LH(ctx[0]), h1 = LH(ctx[1]);", "    if (nctx >= 2 && !BLOCKS) { int g0 = LG(ctx[0]), h0 = LH(ctx[0]), h1 = LH(ctx[1]);")
rep("static int CROSS = 0, FRONTSAFE = 0, OVMAX = 1;", "static int CROSS = 0, FRONTSAFE = 0, OVMAX = 1, BLOCKS = 0;")
# switches
old3 = "    if (getenv(\"PROF_ALPHA\")) ALPHA = atoi(getenv(\"PROF_ALPHA\"));"
rep(old3, old3 + "\n    if (getenv(\"PROF_CROSS\")) CROSS = atoi(getenv(\"PROF_CROSS\"));\n    if (getenv(\"PROF_FRONTSAFE\")) FRONTSAFE = atoi(getenv(\"PROF_FRONTSAFE\"));\n    if (getenv(\"PROF_BLOCKS\")) BLOCKS = atoi(getenv(\"PROF_BLOCKS\"));\n    if (ALPHA >> 6) OVMAX = 2;")
# PROF_XCRED=c: a letter gets c more credit for every row that it overtakes (one more inversion each); only the
# rows of the context are counted, so the credit is never larger than the number of crossings
rep("    const int CRL = CR + GW * (LG(l) - 1);\n", "    int CRL = CR + GW * (LG(l) - 1);\n"
    "    if (CROSS == 1 && XCRED) { int cum = LG(l); for (size_t i = 0; i < nd.ctx.size(); i++) { if (cum + LC(nd.ctx[i]) < LC(l)) CRL += XCRED; cum += LG(nd.ctx[i]); if (cum >= LC(l)) break; } }\n")
rep("static int GW = 0;\n", "static int GW = 0, XCRED = 0;\n")
rep("    if (getenv(\"PROF_GW\")) GW = atoi(getenv(\"PROF_GW\"));", "    if (getenv(\"PROF_GW\")) GW = atoi(getenv(\"PROF_GW\"));\n    if (getenv(\"PROF_XCRED\")) XCRED = atoi(getenv(\"PROF_XCRED\"));")
open(W + "profauto10.cpp", "w", encoding="utf-8").write(s)
print("written profauto10.cpp")
