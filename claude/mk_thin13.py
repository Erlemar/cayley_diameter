"""Builds thin13.cpp from thin12.cpp: the closing letters are no longer part of the table.  The closing test of a node
is computed on the fly from its generators: read closing letter 1, close under moves and forced drops, read
letter 2, ..., and look for a sorted line with credit >= 0.  (Images of derived configurations are derived from the
images of the generators, so the generators are enough.)"""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin12.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:80])
    s = s.replace(old, new)
rep("// thin12: offline stream search", "// thin13 (built by mk_thin13.py from thin12.cpp): the closing test is computed on the fly, the table holds ordinary\n// configurations only.\n// thin12: offline stream search")
# the table: no closing phases
rep("            if (!NOCLOSE && (c.hp & 3) == 1) { Cfg d; if (add_any(c, CLOSING[0].kind, CLOSING[0].h, CLOSING[0].g, CLOSING[0].ov, 0, CAPC, d) == 0) { d.ph = 1; Key kd = pack(d); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } } }\n", "")
rep("        } else if (c.ph < NCL) {\n            const CL &cl = CLOSING[c.ph]; Cfg d; if (add_any(c, cl.kind, cl.h, cl.g, cl.ov, 0, CAPC, d) == 0) { d.ph = c.ph + 1; Key kd = pack(d); insert(kd, fresh); if (fresh) { QA.push_back(kd.a); QB.push_back(kd.b); } }\n        }", "        }")
rep("            if (!NOCLOSE && (c.hp & 3) == 1) { Cfg d; if (add_any(c, CLOSING[0].kind, CLOSING[0].h, CLOSING[0].g, CLOSING[0].ov, 0, CAPC, d) == 0) { d.ph = 1; nxt[i] = (int32_t)lookup(pack(d)); } }\n", "")
rep("        } else if (c.ph < NCL) {\n            const CL &cl = CLOSING[c.ph]; Cfg d; if (add_any(c, cl.kind, cl.h, cl.g, cl.ov, 0, CAPC, d) == 0) { d.ph = c.ph + 1; nxt[i] = (int32_t)lookup(pack(d)); }\n        }", "        }")
# keep the keys of the configurations (QA, QB); free only the hash table
rep("    { std::vector<u64>().swap(KA); std::vector<u64>().swap(KB); std::vector<uint32_t>().swap(ID); std::vector<u64>().swap(QA); std::vector<u64>().swap(QB); }",
    "    { std::vector<u64>().swap(KA); std::vector<u64>().swap(KB); std::vector<uint32_t>().swap(ID); }")
# remove the K0 table
a = s.index("    // K0: least credit with which the closing letters can be read and the line sorted")
b = s.index("    int NT = omp_get_max_threads();")
s = s[:a] + s[b:]
# on-the-fly closing test
old = "            if (!NOCLOSE && pletter[hh] == 1 && mytag == 2) {\n                s_ctests++; int best = -1000;\n                for (size_t e = f_off[hh]; e < f_off[hh + 1]; e++) { int k0 = K0[g_id[e]]; if (k0 < INF) { int sl = (int)g_v[e] - k0; if (sl > best) best = sl; } }\n                if (best < 0) { s_cfail++; cres[hh - head] = 2; } else { cres[hh - head] = 1; if (best < s_slack) s_slack = best; }\n            }"
new = '''            if (!NOCLOSE && pletter[hh] == 1 && mytag == 2) {
                // best-first search over (configuration, closing phase).  key = 3 * moves - credit of the generator;
                // in phase ph (ph closing letters read) the key may not exceed CR * ph.  A sorted line after the last
                // closing letter is the goal.  States whose key plus three times the least number of moves still
                // needed exceeds CR * NCL are dropped.
                s_ctests++; int best = -1000;
                static const int FUT[NCL + 1] = { 0, 12, 8, 3, 0 };     // crossings that the closing letters still to come bring
                const int OFF = 64; std::unordered_map<Key, int, KeyHash> &seen = wk.cseen; seen.clear();
                std::vector<std::vector<Key> > &cb = wk.cbucket; int lo = 1000, hi2 = -1000;
                auto consider = [&](const Cfg &d2, int key) {
                    int inv = 0; for (int x = 0; x < d2.n; x++) for (int y = x + 1; y < d2.n; y++) if (d2.rk[x] > d2.rk[y]) inv++;
                    int need = (inv + FUT[d2.ph] + 2) / 3;
                    if (key + 3 * need > CR * NCL) return;
                    if (key > CR * d2.ph) return;
                    Key kd = pack(d2); auto it = seen.find(kd);
                    if (it != seen.end() && it->second <= key) return;
                    seen[kd] = key; int bi = key + OFF; if (bi < 0) bi = 0; cb[bi].push_back(kd); if (bi < lo) lo = bi; if (bi > hi2) hi2 = bi; };
                for (size_t e = f_off[hh]; e < f_off[hh + 1]; e++) { Key k; k.a = QA[g_id[e]]; k.b = QB[g_id[e]]; Cfg c; unpack(k, c); Cfg d;
                    if (add_any(c, CLOSING[0].kind, CLOSING[0].h, CLOSING[0].g, CLOSING[0].ov, 0, CAPC, d) != 0) continue; d.ph = 1; consider(d, -(int)g_v[e]); }
                Cfg sc[48]; bool found = false; int foundkey = 0;
                for (int bi = (lo < 0 ? 0 : lo); bi <= CR * NCL + OFF && !found; bi++) {
                    if (bi >= (int)cb.size()) break;
                    std::vector<Key> &bk = cb[bi];
                    for (size_t t2 = 0; t2 < bk.size() && !found; t2++) { Key kk = bk[t2]; int key = bi - OFF; auto it = seen.find(kk); if (it == seen.end() || it->second != key) continue;
                        Cfg c; unpack(kk, c);
                        if (c.ph == NCL) { bool so = true; for (int x = 0; x + 1 < c.n; x++) if (c.rk[x] > c.rk[x + 1]) { so = false; break; } if (so) { found = true; foundkey = key; break; } }
                        if (droppable(c)) { Cfg d2; do_drop(c, d2); consider(d2, key); continue; }
                        int cnt = move_succ(c, sc); for (int j = 0; j < cnt; j++) consider(sc[j], key + MC);
                        if (c.ph < NCL) { const CL &cl = CLOSING[c.ph]; Cfg d; if (add_any(c, cl.kind, cl.h, cl.g, cl.ov, 0, CAPC, d) == 0) { d.ph = c.ph + 1; consider(d, key); } } }
                }
                for (int bi = 0; bi < (int)cb.size(); bi++) cb[bi].clear();
                if (found) best = CR * NCL - foundkey;
                if (best < 0) { s_cfail++; cres[hh - head] = 2; } else { cres[hh - head] = 1; if (best < s_slack) s_slack = best; }
            }'''
rep(old, new)
# Key hashing helpers and per-thread buckets
rep("struct Key { u64 a, b; };", "struct Key { u64 a, b; bool operator==(const Key &o) const { return a == o.a && b == o.b; } };\nstruct KeyHash { size_t operator()(const Key &k) const { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 29; return (size_t)x; } };")
rep("    struct Work { std::vector<signed char> val; std::vector<char> der; std::vector<uint32_t> touched; std::vector<std::vector<uint32_t> > bucket; std::vector<std::pair<uint32_t, signed char> > fullset, gens; };",
    "    struct Work { std::vector<signed char> val; std::vector<char> der; std::vector<uint32_t> touched; std::vector<std::vector<uint32_t> > bucket; std::vector<std::vector<Key> > cbucket; std::unordered_map<Key, int, KeyHash> cseen; std::vector<std::pair<uint32_t, signed char> > fullset, gens; };")
rep("works[t].bucket.resize(18 * 128 + 2); }", "works[t].bucket.resize(18 * 128 + 2); works[t].cbucket.resize(160); }")
rep("    printf(\"move edges %zu, configurations in the closing phases %zu%c\", mv_dst.size(), nclosing, 10); fflush(stdout);", "    printf(\"move edges %zu%c\", mv_dst.size(), 10); fflush(stdout);")
open(W + "thin13.cpp", "w", encoding="utf-8").write(s)
print("written thin13.cpp")
