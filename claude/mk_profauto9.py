"""Builds profauto9.cpp from profauto7.cpp: as mk_profauto8.py (parallel batches, locks), but the functions are
expanded in the order of their best credit (least first) instead of breadth first, and a function that is still
waiting is dropped when a new function with the same or a shorter context is at most as good everywhere."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "mk_profauto8.py", encoding="utf-8").read()
src = src.replace("profauto8_loop.txt", "profauto9_loop.txt").replace("W + \"profauto8.cpp\"", "W + \"profauto9.cpp\"").replace("written profauto8.cpp", "written profauto9.cpp")
src = src.replace("// profauto8: profauto7.cpp with parallel batches (OpenMP); the caches are protected by locks.  PROF_BATCH = functions\n// in one batch (default 256).",
                  "// profauto9: profauto7.cpp with parallel batches (OpenMP) and best-first order (PROF_ORDER=0: breadth first).\n// PROF_BATCH = functions in one batch (default 64).")
exec(compile(src, "mk_profauto8_as_9", "exec"))
s = open(W + "profauto9.cpp", encoding="utf-8").read()
old = "        for (size_t f = 0; f < nodes.size(); f++) { const Node &o = nodes[f]; fprintf(fo, \"%d \", o.tag);"
assert s.count(old) == 1
s = s.replace(old, "        for (size_t f = 0; f < nodes.size(); f++) { if (dead[f]) continue; const Node &o = nodes[f]; fprintf(fo, \"%d \", o.tag);")
s = s.replace("#include <algorithm>\n#include <omp.h>", "#include <algorithm>\n#include <queue>\n#include <omp.h>")
open(W + "profauto9.cpp", "w", encoding="utf-8").write(s)
print("patched profauto9.cpp")
