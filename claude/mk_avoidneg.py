"""Builds avoidneg.cpp: the head of avoid.cpp (graph of words without a universal seam, Howard) plus a new main."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "avoid.cpp", encoding="utf-8").read()
a = s.index("int main(int argc, char **argv) {")
head = s[:a]
tail = open(W + "avoidneg_tail.txt", encoding="utf-8").read()
open(W + "avoidneg.cpp", "w", encoding="utf-8").write(head + tail)
print("written avoidneg.cpp")
