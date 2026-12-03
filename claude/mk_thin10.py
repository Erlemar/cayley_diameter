"""Builds thin10.cpp from thin9.cpp: the same antichain construction, but the frontier is processed in parallel
batches (OpenMP).  A new function is tested against the functions kept before its batch; inside a batch only exact
duplicates are dropped.  Keeping more functions than needed is sound."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin9.cpp", encoding="utf-8").read()
a = s.index("    // the antichain construction")
head = s[:a]
head = head.replace("#include <algorithm>", "#include <algorithm>\n#include <unordered_map>\n#include <omp.h>", 1)
head = head.replace("// thin9: antichain subset construction", "// thin10 (parallel batches, built by mk_thin10.py from thin9.cpp)\n// environment: THIN10_BATCH (1024), THIN10_STOPEMPTY (0), THIN10_DUMP (file for the kept functions), OMP_NUM_THREADS\n// thin9: antichain subset construction", 1)
tail = open(W + "thin10_tail.txt", encoding="utf-8").read()
open(W + "thin10.cpp", "w", encoding="utf-8").write(head + tail)
print("written thin10.cpp")
