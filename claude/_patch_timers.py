W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "profauto7.cpp", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:110])
    s = s.replace(old, new)
if "TIMERS" not in s:
    rep("// one letter: from (f, V, V1, ctx) to the new node\nstatic void step(const Node &nd, int l, Node &out) {",
        "// coarse timers (seconds summed over threads): closure, rolling, deferring, domination   [TIMERS]\n"
        "#include <chrono>\nstatic double TM[4] = {0, 0, 0, 0};\n"
        "static inline double nowsec() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }\n"
        "static inline void tadd(int i, double t0) { double d = nowsec() - t0;\n#pragma omp atomic\n    TM[i] += d;\n}\n"
        "// one letter: from (f, V, V1, ctx) to the new node\nstatic void step(const Node &nd, int l, Node &out) {\n    double t0 = nowsec();")
    rep("    closure(out.f, ctx.data(), n, CMAX);\n", "    closure(out.f, ctx.data(), n, CMAX);\n    tadd(0, t0);\n")
    rep("            // (1) rolling: rows x, y, l and up to two rows on the right of l (fresh, never touched)\n", "            double t1 = nowsec();\n            // (1) rolling: rows x, y, l and up to two rows on the right of l (fresh, never touched)\n")
    rep("            // (2) deferring from the standard states of the new function with at most DEFER rows\n", "            tadd(1, t1); double t2 = nowsec();\n            // (2) deferring from the standard states of the new function with at most DEFER rows\n")
    i = s.index("            // (2) deferring from the standard states of the new function with at most DEFER rows\n")
    j = s.index("        } }\n}\nstatic std::string wordstr", i)
    s = s[:j] + "            tadd(2, t2);\n" + s[j:]
    open(W + "profauto7.cpp", "w", encoding="utf-8").write(s)
t = open(W + "profauto9_loop.txt", encoding="utf-8").read()
if "tadd(3" not in t:
    old = "                if (dominated(nn, depof(nn), 0)) { s_pruned++; continue; }"
    assert t.count(old) == 1
    t = t.replace(old, "                double td = nowsec(); bool dm = dominated(nn, depof(nn), 0); tadd(3, td);\n                if (dm) { s_pruned++; continue; }")
    old2 = "    printf(\"expanded %zu, dropped while waiting %zu, still waiting %zu%c\", expanded, killed, pq.size(), 10);"
    assert t.count(old2) == 1
    t = t.replace(old2, old2 + "\n    printf(\"thread-seconds: closure %.0f, rolling %.0f, deferring %.0f, domination %.0f%c\", TM[0], TM[1], TM[2], TM[3], 10);")
    open(W + "profauto9_loop.txt", "w", encoding="utf-8").write(t)
print("patched: timers")
