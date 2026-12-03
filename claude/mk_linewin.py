"""Builds linewin.cpp from the primitives of thin12.cpp and linewin_main.txt."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "thin12.cpp", encoding="utf-8").read()
a = s.index("int main(int argc, char **argv) {")
head = s[:a].replace("#include <omp.h>\n", "")
open(W + "linewin.cpp", "w", encoding="utf-8").write(head + open(W + "linewin_main.txt", encoding="utf-8").read())
print("written linewin.cpp")
