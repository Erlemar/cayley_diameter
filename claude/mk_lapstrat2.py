"""Builds lapstrat2.cpp from lapstrat.cpp and lapstrat2_tail.txt: all seeds, one global strategy, endings that every
reachable state can finish, and the list of universal seams (u | sigma) for avoid.exe."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "lapstrat.cpp", encoding="utf-8").read()
a = s.index("    // seed\n")
head = s[:a]
old = "usage: lapstrat BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT seedword [PREF=0] [show=0] [maxcfg=14000000] [LS=0]"
assert old in head
head = head.replace(old, "usage: lapstrat2 BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT LU LS outfile [PREF=3] [maxcfg=14000000]")
i0 = head.index("    RSTR = atoi(argv[6]);"); i1 = head.index("    BUDG = 1; DUMPOK = 1;")
head = head[:i0] + "    RSTR = atoi(argv[6]); SMAX = atoi(argv[7]); CMAX = atoi(argv[8]); int CINIT = atoi(argv[9]); int LU = atoi(argv[10]); int LS = atoi(argv[11]); const char *outfile = argv[12];\n    int PREF = argc > 13 ? atoi(argv[13]) : 3;\n    size_t maxcfg = argc > 14 ? (size_t)atoll(argv[14]) : 14000000;\n" + head[i1:]
assert "if (argc < 11) {" in head
head = head.replace("if (argc < 11) {", "if (argc < 13) {")
tail = open(W + "lapstrat2_tail.txt", encoding="utf-8").read()
open(W + "lapstrat2.cpp", "w", encoding="utf-8").write(head + tail)
print("written lapstrat2.cpp")
