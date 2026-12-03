"""Builds avoidneg2.cpp: the head of avoid.cpp plus the main program for rings with two more right-movers."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "avoid.cpp", encoding="utf-8").read()
a = s.index("int main(int argc, char **argv) {")
open(W + "avoidneg2.cpp", "w", encoding="utf-8").write(s[:a] + open(W + "avoidneg2_tail.txt", encoding="utf-8").read())
print("written avoidneg2.cpp")
