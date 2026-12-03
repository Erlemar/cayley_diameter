"""Adds states with open pairs ("dirt") to profauto7.cpp.

A state may have up to DIRT pairs of tokens of the same type out of order (PROF_DIRT, default 0 = clean states only).
Such a state is its pattern (the progress vector of the arrangement in which the tokens of each type are put in
order) plus a code of the deviation: at most two entries, each (type, index x, shape) with shape 1 = the tokens x and
x+1 of that type are exchanged, 2 = the three tokens x, x+1, x+2 stand in the order x+1, x+2, x, 3 = in the order
x+2, x, x+1.  The key of a state is 128 bits: the old key in the low half, the code in the high half.
With PROF_DIRT > 0 the closure uses gadgets that stop at every state (clean or not); the fronts (deferred regions)
keep using the clean gadgets."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:120])
    s = s.replace(old, new)


assert "DIRT" not in s
# ---- types
rep("typedef unsigned long long u64;", "typedef unsigned long long u64;\ntypedef unsigned __int128 u128;\nstruct H128 { size_t operator()(u128 k) const { u64 x = (u64)k * 0x9E3779B97F4A7C15ULL ^ ((u64)(k >> 64) + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; return (size_t)x; } };")
rep("typedef std::unordered_map<u64, int> Func;", "typedef std::unordered_map<u128, int, H128> Func;")
rep("static inline u64 skey(int r, const int *p, const int *tr) { u64 k = (u64)r;", "static inline u128 skey(int r, const int *p, const int *tr) { u64 k = (u64)r;")
rep("static inline int sunkey(u64 k, int *p, int *tr) { int r = (int)(k & 15);", "static inline int sunkey(u128 kk, int *p, int *tr) { u64 k = (u64)kk; int r = (int)(k & 15);")
rep("DEFER = 3, TAGS = 0, BAND = -1, TOPN = -1;", "DEFER = 3, TAGS = 0, BAND = -1, TOPN = -1, DIRT = 0;")
# ---- dirt code helpers and the second gadget search, placed before the states of the standard part
helpers = r'''// ---- states with open pairs (dirt) ----
static inline u64 dirtof(u128 k) { return (u64)(k >> 64); }
static inline u128 withdirt(u128 k, u64 d) { return (u128)(u64)k | ((u128)d << 64); }
static inline int dent(int type, int x, int shape) { return (type << 7) | (x << 2) | shape; }
static inline u64 dpack(int e1, int e2) { if (e1 == 0) { e1 = e2; e2 = 0; } if (e2 != 0 && e2 < e1) { int t = e1; e1 = e2; e2 = t; } return (u64)e1 | ((u64)e2 << 8); }
// applies a deviation entry to the ranks at the positions pos[x], pos[x+1], (pos[x+2])
static bool dapply(int *a, const int *pos, int n, int e) { int x = (e >> 2) & 31, sh = e & 3; if (sh == 0) return true;
    if (sh == 1) { if (x + 1 >= n) return false; int t = a[pos[x]]; a[pos[x]] = a[pos[x + 1]]; a[pos[x + 1]] = t; return true; }
    if (x + 2 >= n) return false; int r0 = a[pos[x]], r1 = a[pos[x + 1]], r2 = a[pos[x + 2]];
    if (sh == 2) { a[pos[x]] = r1; a[pos[x + 1]] = r2; a[pos[x + 2]] = r0; } else { a[pos[x]] = r2; a[pos[x + 1]] = r0; a[pos[x + 2]] = r1; } return true; }
// deviation entries of a sequence of identities (0, 1, 2, ... when in order); returns the number of inversions or -1
static int ddecode(const int *idn, int n, int type, int *ent, int &nent) { int inv = 0;
    for (int x = 0; x < n; ) { if (idn[x] == x) { x++; continue; }
        if (x + 1 < n && idn[x] == x + 1 && idn[x + 1] == x) { if (nent >= 2) return -1; ent[nent++] = dent(type, x, 1); inv += 1; x += 2; continue; }
        if (x + 2 < n && idn[x] == x + 1 && idn[x + 1] == x + 2 && idn[x + 2] == x) { if (nent >= 2) return -1; ent[nent++] = dent(type, x, 2); inv += 2; x += 3; continue; }
        if (x + 2 < n && idn[x] == x + 2 && idn[x + 1] == x && idn[x + 2] == x + 1) { if (nent >= 2) return -1; ent[nent++] = dent(type, x, 3); inv += 2; x += 3; continue; }
        return -1; }
    return inv; }
struct Edge2 { std::string to; u64 d; int cost; };
static std::unordered_map<std::string, std::vector<Edge2> > GCACHE2;
// classification of an arrangement: is it a state (no right-mover beyond its place, at most DIRT same-type pairs out of
// order, of the shapes above)?  If so: its pattern progress pp and its code.
static bool classify(const Zone &z, const int *b, int m, const int *tyr, const int *rowofrank, const int *lidx, std::string &pp, u64 &dc) {
    int r = z.r; int ll = -1; for (int i = 0; i < m; i++) { if (tyr[b[i]] == 1) { if (b[i] > ll) ll = b[i]; } else if (b[i] < ll) return false; }      // a left-mover with a larger rank stands before a right-mover
    int idR[16], idL[32], nR = 0, nL = 0; for (int i = 0; i < m; i++) { if (tyr[b[i]] == 0) idR[nR++] = rowofrank[b[i]]; else idL[nL++] = lidx[b[i]]; }
    int ent[2], nent = 0; int i1 = ddecode(idR, nR, 0, ent, nent); if (i1 < 0) return false; int i2 = ddecode(idL, nL, 1, ent, nent); if (i2 < 0) return false; if (i1 + i2 > DIRT) return false;
    pp.assign(r, 48); int cl = 0, kk = 0; for (int i = 0; i < m; i++) { if (tyr[b[i]] == 1) cl++; else { pp[kk] = (char)(48 + cl - z.G[kk]); kk++; } }
    for (int k = 0; k < r; k++) { int v = pp[k] - 48; if (v < 0 || v > z.c[k]) return false; }
    dc = dpack(nent > 0 ? ent[0] : 0, nent > 1 ? ent[1] : 0); return true; }
// gadgets from a state (progress p, code dc): sequences of at most GMAX monotone moves that end in a state and pass
// through no other state; and the macro edges
static const std::vector<Edge2> &gadgets2(const Zone &z, const int *p, u64 dc) {
    static const std::vector<Edge2> none;
    std::string key; key.reserve(3 * z.r + 3); for (int k = 0; k < z.r; k++) { key += (char)(48 + z.c[k]); key += (char)(48 + z.g[k]); key += (char)(48 + p[k]); } key += (char)126; key += (char)(1 + (dc & 255)); key += (char)(1 + ((dc >> 8) & 255));
    { const std::vector<Edge2> *hit = 0;
#pragma omp critical(g2cache)
      { auto it = GCACHE2.find(key); if (it != GCACHE2.end()) hit = &it->second; }
      if (hit) return *hit; }
    std::vector<Edge2> out; long long mynodes = 0;
    auto finish = [&]() -> const std::vector<Edge2> & { const std::vector<Edge2> *res = 0;
#pragma omp critical(g2cache)
      { auto it2 = GCACHE2.find(key); if (it2 == GCACHE2.end()) { std::vector<Edge2> &v = GCACHE2[key]; v.swap(out); res = &v; gcalls += 1; gnodes += mynodes; } else res = &it2->second; }
      return *res; };
    int r = z.r;
    for (int k = 0; k + 1 < r; k++) { if (z.G[k] + p[k] > z.G[k + 1] + p[k + 1] || z.G[k] + z.c[k] > z.G[k + 1] + z.c[k + 1]) return finish(); }
    for (int k = 0; k < r; k++) { if (p[k] > z.c[k] || z.G[k] + z.c[k] > z.NL) return finish(); }
    int a0[48], tyr[48], rowofrank[48]; int m = build(z, p, a0, tyr, rowofrank); if (m > 24) { return finish(); }
    int lidx[48]; { int c = 0; for (int rk = 0; rk < m; rk++) lidx[rk] = tyr[rk] == 1 ? c++ : -1; }
    { int posR[16], posL[32], nR = 0, nL = 0; for (int i = 0; i < m; i++) { if (tyr[a0[i]] == 0) posR[nR++] = i; else posL[nL++] = i; }
        for (int t = 0; t < 2; t++) { int e = (int)((dc >> (8 * t)) & 255); if (!e) continue; if (!((e >> 7) ? dapply(a0, posL, nL, e) : dapply(a0, posR, nR, e))) return finish(); } }
    std::unordered_map<A2, int, A2H> seen; seen[packarr(a0, m)] = 0;
    std::vector<std::vector<int> > layer, next; { std::vector<int> st(a0, a0 + m); st.push_back(100); st.push_back(-100); layer.push_back(st); }
    std::map<std::pair<std::string, u64>, int> found;
    for (int d = 1; d <= GMAX && !layer.empty(); d++) { next.clear();
        for (size_t t = 0; t < layer.size(); t++) { int a[48]; memcpy(a, layer[t].data(), sizeof(int) * m); int slo = layer[t][m], shi = layer[t][m + 1];
            for (int q = 0; q + 3 < m; q++) for (int dir = 0; dir < 2; dir++) {
                if (CONN >= 0 && shi >= slo && (q > shi + CONN || q + 3 < slo - CONN)) continue;
                int dl = 0;
                if (dir == 0) { for (int i = 1; i <= 3; i++) dl += (a[q + i] < a[q]) ? -1 : 1; } else { for (int i = 0; i <= 2; i++) dl += (a[q + i] > a[q + 3]) ? -1 : 1; }
                if (dl != -3 && dl != -1) continue;
                int b[48]; memcpy(b, a, sizeof(int) * m);
                if (dir == 0) { int x = b[q]; b[q] = b[q + 1]; b[q + 1] = b[q + 2]; b[q + 2] = b[q + 3]; b[q + 3] = x; } else { int x = b[q + 3]; b[q + 3] = b[q + 2]; b[q + 2] = b[q + 1]; b[q + 1] = b[q]; b[q] = x; }
                A2 kk = packarr(b, m); if (seen.count(kk)) { continue; } seen[kk] = d; mynodes += 1;
                std::string pp; u64 d2;
                if (classify(z, b, m, tyr, rowofrank, lidx, pp, d2)) { auto fk = std::make_pair(pp, d2); if (!found.count(fk)) found[fk] = d; }
                else if (d < GMAX) { std::vector<int> st(b, b + m); st.push_back(std::min(slo, q)); st.push_back(std::max(shi, q + 3)); next.push_back(st); }
            } }
        layer.swap(next); }
    if (!MACRO.empty()) { char ts[48]; for (int i = 0; i < m; i++) ts[i] = tyr[a0[i]] == 0 ? 49 : 48;
        for (int w = 2; w <= 6 && w <= m; w++) for (int o = 0; o + w <= m; o++) { std::string bs(ts + o, w); auto itm = MACRO.find(bs); if (itm == MACRO.end()) continue;
            for (auto &mc : itm->second) { if (mc.second > MACMAX) continue; int b[48]; memcpy(b, a0, sizeof(int) * m); int rt[8], lt[8], nr = 0, nl = 0; for (int j = 0; j < w; j++) { if (ts[o + j] == 49) rt[nr++] = a0[o + j]; else lt[nl++] = a0[o + j]; }
                int ir = 0, il = 0; for (int j = 0; j < w; j++) b[o + j] = mc.first[j] == 49 ? rt[ir++] : lt[il++];
                std::string pp; u64 d2; if (!classify(z, b, m, tyr, rowofrank, lidx, pp, d2)) continue;
                auto fk = std::make_pair(pp, d2); auto itf = found.find(fk); if (itf == found.end() || itf->second > mc.second) found[fk] = mc.second; } } }
    for (auto &e : found) out.push_back(Edge2{ e.first.first, e.first.second, e.second });
    return finish();
}
// may the last r - rr rows be dropped from a state with the code dc?  (no entry may touch a dropped token)
static bool dropok(const Zone &z, int rr, u64 dc) { if (!dc) return true; int NL2 = rr > 0 ? z.G[rr - 1] + z.c[rr - 1] : 0;
    for (int t = 0; t < 2; t++) { int e = (int)((dc >> (8 * t)) & 255); if (!e) continue; int x = (e >> 2) & 31, top = x + ((e & 3) == 1 ? 1 : 2);
        if (e >> 7) { if (top >= NL2) return false; } else { if (top >= rr) return false; } }
    return true; }
// the code after a new row with g left-movers has been put on the left
static bool dshift(u64 dc, int g, u64 &out) { int ent[2]; for (int t = 0; t < 2; t++) { int e = (int)((dc >> (8 * t)) & 255); if (e) { int x = (e >> 2) & 31; x += (e >> 7) ? g : 1; if (x + 2 > 31) return false; e = (e & 0x83) | (x << 2); } ent[t] = e; } out = dpack(ent[0], ent[1]); return true; }
'''
rep("// states of the standard part: key = r, then for each row progress (3 bits) and truncation (3 bits: 0 none, else code + 1)",
    "// states of the standard part: key = r, then for each row progress (3 bits) and truncation (3 bits: 0 none, else code + 1)\n// (the high half of the 128-bit key is the code of the open pairs, see below)")
# helpers must come after zone_of (which follows skey/sunkey); insert before the closure
rep("// closure of a function under the gadgets of the zones of its states; complete rows at the right end are dropped\n", helpers + "// closure of a function under the gadgets of the zones of its states; complete rows at the right end are dropped\n")
# ---- closure
rep("    std::vector<std::vector<u64> > bucket(cap + 1);", "    std::vector<std::vector<u128> > bucket(cap + 1);")
rep("for (size_t t = 0; t < bucket[v].size(); t++) { u64 k = bucket[v][t]; auto it = f.find(k); if (it == f.end() || it->second != v) continue;",
    "for (size_t t = 0; t < bucket[v].size(); t++) { u128 k = bucket[v][t]; auto it = f.find(k); if (it == f.end() || it->second != v) continue;")
rep("        Zone z; zone_of(ctx, r, tr, z);\n        const std::vector<Edge> &ed = gadgets(z, p);\n        for (const Edge &e : ed) {",
    "        Zone z; zone_of(ctx, r, tr, z);\n"
    "        if (DIRT > 0) { const std::vector<Edge2> &ed2 = gadgets2(z, p, dirtof(k));\n"
    "            for (const Edge2 &e : ed2) { int nv = v - MC * e.cost; if (nv < 0) continue; int q[12]; for (int i = 0; i < r; i++) q[i] = e.to[i] - 48;\n"
    "                int rr = r; while (rr > 0 && q[rr - 1] == z.c[rr - 1] && !(rr == 1 && tr[0] >= 0) && dropok(z, rr - 1, e.d)) rr--;\n"
    "                u128 nk = withdirt(skey(rr, q, tr), e.d); auto it2 = f.find(nk); if (it2 == f.end() || it2->second < nv) { f[nk] = nv; bucket[nv].push_back(nk); } }\n"
    "            continue; }\n"
    "        const std::vector<Edge> &ed = gadgets(z, p);\n        for (const Edge &e : ed) {")
rep("            u64 nk = skey(rr, q, tr); auto it2 = f.find(nk); if (it2 == f.end() || it2->second < nv) { f[nk] = nv; bucket[nv].push_back(nk); } } }\n}",
    "            u128 nk = skey(rr, q, tr); auto it2 = f.find(nk); if (it2 == f.end() || it2->second < nv) { f[nk] = nv; bucket[nv].push_back(nk); } } }\n}")
# ---- step: standard states keep their code (shifted)
rep("        u64 k = skey(r + 1, q, t2); int v = std::min(e.second + CR, CMAX); auto it = out.f.find(k); if (it == out.f.end() || it->second < v) out.f[k] = v; }\n    // launches",
    "        u64 dsh = 0; if (dirtof(e.first) && !dshift(dirtof(e.first), LG(l), dsh)) continue;\n"
    "        u128 k = withdirt(skey(r + 1, q, t2), dsh); int v = std::min(e.second + CR, CMAX); auto it = out.f.find(k); if (it == out.f.end() || it->second < v) out.f[k] = v; }\n    // launches")
rep("        u64 k = skey(2, q, t2); int v = std::min(v1 + CR, CMAX); auto it = out.f.find(k); if (it == out.f.end() || it->second < v) out.f[k] = v; }",
    "        u128 k = skey(2, q, t2); int v = std::min(v1 + CR, CMAX); auto it = out.f.find(k); if (it == out.f.end() || it->second < v) out.f[k] = v; }")
# deferring only from states without open pairs
rep("            for (auto &e : out.f) { int p[12], tr[12]; int r = sunkey(e.first, p, tr); if (r > DEFER) continue;",
    "            for (auto &e : out.f) { if (dirtof(e.first)) continue; int p[12], tr[12]; int r = sunkey(e.first, p, tr); if (r > DEFER) continue;")
# pruning helpers
rep("auto score = [&](u64 k, int c) {", "auto score = [&](u128 k, int c) {")
rep("std::vector<std::pair<int, u64> > v; for (auto &e : out.f)", "std::vector<std::pair<int, u128> > v; for (auto &e : out.f)")
# cost mode and credit mode: the complete state is the key 0
# dump: the code after the digits of a state
rep("for (int i = 0; i < r; i++) { fprintf(fo, \"%d\", p[i]); if (tr[i] >= 0) fprintf(fo, \"%d\", tr[i]); else fprintf(fo, \"-\"); } fprintf(fo, \":%d\", e.second); }",
    "for (int i = 0; i < r; i++) { fprintf(fo, \"%d\", p[i]); if (tr[i] >= 0) fprintf(fo, \"%d\", tr[i]); else fprintf(fo, \"-\"); } if (dirtof(e.first)) fprintf(fo, \"~%llx\", dirtof(e.first)); fprintf(fo, \":%d\", e.second); }")
rep("    if (getenv(\"PROF_TAGS\")) TAGS = atoi(getenv(\"PROF_TAGS\"));", "    if (getenv(\"PROF_TAGS\")) TAGS = atoi(getenv(\"PROF_TAGS\"));\n    if (getenv(\"PROF_DIRT\")) DIRT = atoi(getenv(\"PROF_DIRT\"));")
open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
print("patched: states with open pairs")
