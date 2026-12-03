"""Trace the code word along a monotone word.  usage: trace_codes.py "p0,..." "left movers a b c" "word"
Prints after every move the cyclic word R<delta>/L<s> (tokens keep their type from the start)."""
import sys

def main():
    arr = [int(v) for v in sys.argv[1].split(",")]
    left = set(int(v) for v in sys.argv[2].split())
    word = sys.argv[3].split()
    n = len(arr); K = len(left)
    e = [(arr[p] - p) % n for p in range(n)]
    tgt = [p + e[p] - (n if p in left else 0) for p in range(n)]
    typ = ["L" if p in left else "R" for p in range(n)]
    def T(q):
        return tgt[q % n] + n * (q // n)
    def show(tag):
        c = [sum(1 for q in range(p + 1, p + 3 * n) if T(q) < tgt[p]) for p in range(n)]
        s = " ".join(("R%d" % (K - c[p])) if typ[p] == "R" else ("L%d" % c[p]) for p in range(n))
        print("%-6s %s   length %d" % (tag, s, sum(c)))
    show("start")
    for m in word:
        star = m.endswith("*"); m2 = m.rstrip("*")
        s = int(m2[:-1]); d = m2[-1]
        vals = [T(s + i) for i in range(4)]; ty = [typ[(s + i) % n] for i in range(4)]
        order = (1, 2, 3, 0) if d == "L" else (3, 0, 1, 2)
        for i in range(4):
            q = s + i
            tgt[q % n] = vals[order[i]] - n * (q // n)
            typ[q % n] = ty[order[i]]
        show(m)

main()
