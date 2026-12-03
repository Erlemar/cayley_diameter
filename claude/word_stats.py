"""Per-token statistics of a word given explicitly.  usage: word_stats.py n "perm" "word"   (word: sL = token at s jumps
right, sR = token at s+3 jumps left, stars ignored).  Prints the pattern after every move and the counts."""
import sys
n = int(sys.argv[1]); arr = [int(x) for x in sys.argv[2].split(",")]; moves = [m.rstrip("*") for m in sys.argv[3].split()]
star = [m.endswith("*") for m in sys.argv[3].split()]
e = [(arr[p] - p) % n for p in range(n)]; K = sum(e) // n
order = sorted(range(n), key=lambda p: -e[p]); typ = ["R"] * n
for p in order[:K]:
    typ[p] = "L"
tok = list(range(n)); own = [0] * n; ownimp = [0] * n; byother = [0] * n; bysame = [0] * n
print("      " + "".join(typ[t] for t in tok))
for mv, st in zip(moves, star):
    s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
    if right:
        j = tok[ps[0]]; others = [tok[ps[i]] for i in (1, 2, 3)]
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = others[0], others[1], others[2], j
    else:
        j = tok[ps[3]]; others = [tok[ps[i]] for i in (0, 1, 2)]
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = j, others[0], others[1], others[2]
    own[j] += 1; ownimp[j] += st
    for t in others:
        if typ[t] != typ[j]:
            byother[t] += 1
        else:
            bysame[t] += 1
    print("%-5s %s  %s%d %s over %s" % (mv + ("*" if st else ""), "".join(typ[t] for t in tok), typ[j], j, "right" if right else "left", " ".join("%s%d" % (typ[t], t) for t in others)))
print("token: own jumps (imperfect), jumped over by the other type, by its own type")
for p in range(n):
    print("  %s%-3d own %d (%d)  other %d  same %d" % (typ[p], p, own[p], ownimp[p], byother[p], bysame[p]))
