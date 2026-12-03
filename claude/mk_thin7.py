"""Builds thin7.cpp from thin4.cpp: subset construction with credit on the stream model, kept as an antichain.
State after a prefix u: F_u(configuration) = largest credit the player can have there.  F is stored by its
generators (stopping configurations whose value does not follow from another stopping configuration by moves and
forced drops).  A new function G is not explored if some kept function F lies below it (every generator of F is in
G with at least that credit): whatever can be read from F can be read from G.  The search ends when no new
function appears; the claim "every word can be read" then holds if no function was empty."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin4.cpp", encoding="utf-8").read()
a = s.index("    int ADV = argc > 10 ? atoi(argv[10]) : 0;")
head = s[:a]
head = head.replace("// usage: thin4 CR CMAX WMAX", "// (thin7: antichain subset construction with credit, built by mk_thin7.py)\n// usage: thin7 CR CMAX WMAX [T=4] [verbose=0] [word or -] [LAM=0] [BLOCKFREE=1] [C0=CMAX] [maxF=2000000] [FLOOR=0]\n// FLOOR: a function also counts as failed if its best credit is below FLOOR (after the first 6 letters)\n// old usage line of thin4: CR CMAX WMAX", 1)
tail = open(W + "thin7_tail.txt", encoding="utf-8").read()
open(W + "thin7.cpp", "w", encoding="utf-8").write(head + tail)
print("written thin7.cpp")
