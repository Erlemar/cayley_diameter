"""Builds lapyanti.cpp from lapydfa.cpp: the same question, explored with an antichain instead of the full subset
construction.  Sets are kept only if no set kept before (same h_prev, same sum of g mod 3) lies below them."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "lapydfa.cpp", encoding="utf-8").read()
a = s.index("    // subsets (vectors of configuration ids, pruned and sorted) and states (subset, lasth, gres)")
head = s[:a]
old = "usage: lapydfa BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT Yfile LU LS outfile deadfile [maxstates=3000000]"
assert old in head
head = head.replace(old, "usage: lapyanti BMOD KMOV LEFT LMAX MCAP RSTR SMAX CMAX CINIT Yfile LU LS outfile deadfile [maxstates=3000000] [GMIN=0] [MINW=6] [ONLY]")
old = "    size_t maxstates = argc > 15 ? (size_t)atoll(argv[15]) : 3000000;"
assert old in head
NL = chr(10)
head = head.replace(old, old + NL
                    + "    int GMIN = argc > 16 ? atoi(argv[16]) : 0;      // only prefixes with at least this total gap are used as starts" + NL
                    + "    int MINW = argc > 17 ? atoi(argv[17]) : 6;      // endings are only tested after this many letters behind the prefix" + NL
                    + "    std::string ONLY = argc > 18 ? argv[18] : \"\";       // only this prefix as start")
tail = open(W + "lapyanti_tail.txt", encoding="utf-8").read()
open(W + "lapyanti.cpp", "w", encoding="utf-8").write(head + tail)
print("written lapyanti.cpp")
