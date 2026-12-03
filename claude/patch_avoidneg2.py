"""One-off patch of avoidneg2_tail.txt: parameter K, short rings kept letter by letter, wrap-around of the gadget window."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
BS = chr(92)
t = open(W + "avoidneg2_tail.txt", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global t
    assert t.count(old) == cnt, (t.count(old), old)
    t = t.replace(old, new)


rep("// usage: avoidneg2 seamfile dumpfile ALLOWBLK [MINLEN=14] [maxshow=10] [SHIFT=10] [failfile]",
    "// K = 1 (one more right-mover): closing edge of reduced weight -1 and a zero path; lengths = 1 mod 3.\n"
    "// Rings shorter than SHIFT + 9 letters are kept letter by letter (every such ring that fails is listed).\n"
    "// usage: avoidneg2 seamfile dumpfile ALLOWBLK [MINLEN=14] [maxshow=10] [SHIFT=10] [failfile] [K=2]")
rep("int SHIFT = argc > 6 ? atoi(argv[6]) : 10; FILE *ff = argc > 7 ? fopen(argv[7], \"w\") : nullptr;",
    "int SHIFT = argc > 6 ? atoi(argv[6]) : 10; FILE *ff = (argc > 7 && strcmp(argv[7], \"-\") != 0) ? fopen(argv[7], \"w\") : nullptr; int K = argc > 8 ? atoi(argv[8]) : 2;")
rep("            if (pos < SM + 8) s.pre.push_back(c);\n", "            if (pos < PCAP - 1) s.pre.push_back(c);\n")
rep("            if (pos + 1 == SM + 8) s.pre.resize(SM);\n", "            if (pos + 1 == PCAP) s.pre.resize(SM);\n")
rep("            if (ps[id].stage == 1 && ps[id].node == e.u && ps[id].len + 1 >= MINLEN && ps[id].pos + 1 >= PCAP) {",
    "            if (ps[id].stage == 1 && ps[id].node == e.u && ps[id].len + 1 >= MINLEN) {")
rep("                if (t.len % 3 == 2 && t.par == 0) {       // 14 = 2 mod 3",
    "                if (t.len % 3 == K && t.par == 0) {       // 14 = 2 mod 3, so the class of the length is exact")
old = ("                    for (int sh = 0; sh <= SM && !ok; sh++) { std::vector<std::pair<int, int> > rr = t.runs[sh]; for (int i = 0; i < sh; i++) advance(rr, t.pre[i]);\n"
       "                        for (auto &r : rr) if (D.par[r.first] == 0 && D.acc[r.second][r.first]) { ok = true; break; } }\n")
new = ("                    bool shortring = t.pos < PCAP; int ell = t.pos;      // exact length when the ring is short (all letters are in pre)\n"
       "                    for (int sh = 0; sh <= SM && !ok; sh++) {\n"
       "                        if (shortring && sh >= ell) break;\n"
       "                        std::vector<std::pair<int, int> > rr = t.runs[sh];\n"
       "                        for (int i = 0; i < sh; i++) { advance(rr, t.pre[i]);\n"
       "                            if (shortring) { int k = ell - sh + i; if (k < 8) { std::vector<int> key(t.pre.begin() + sh, t.pre.end()); key.insert(key.end(), t.pre.begin(), t.pre.begin() + i + 1);\n"
       "                                auto it = D.gad.find(key); if (it != D.gad.end()) for (auto &g : it->second) rr.push_back(g); } } }\n"
       "                        for (auto &r : rr) if (D.par[r.first] == 0 && D.acc[r.second][r.first]) { ok = true; break; } }\n")
rep(old, new)
rep("    // type A: one edge of reduced weight -2\n    for (auto &e : neg2) {",
    "    // type A: one closing edge (reduced weight -2 for K = 2, -1 for K = 1) and a zero path\n    for (auto &e : (K == 2 ? neg2 : neg1)) {")
rep("    printf(\"type A (one edge of reduced weight -2): families", "    printf(\"type A (one negative edge and a zero path): families")
rep("    for (auto &e : neg1) {\n        done++;", "    for (auto &e : neg1) {\n        if (K != 2) break;\n        done++;")
rep("    printf(\"origins 0..%d after the closing edge, rings of at least %d letters; largest product %zu" + BS + "n\", SHIFT, std::max(MINLEN, PCAP), maxprod);",
    "    printf(\"K = %d, origins 0..%d after the closing edge, rings of at least %d letters; largest product %zu" + BS + "n\", K, SHIFT, MINLEN, maxprod);")
open(W + "avoidneg2_tail.txt", "w", encoding="utf-8").write(t)
print("patched")
