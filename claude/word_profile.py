"""Where the imperfect moves sit in optimal words of random tight rings.  usage: word_profile.py a b count seed"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "lift_stats.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "lift_stats", "exec"), ns)
a, b, count, seed = (int(x) for x in sys.argv[1:5]); rng = random.Random(seed); n = a + b
for it in range(count):
    w = ns["ns"]["random_ring"](a, b, rng); arr = ns["ns"]["build"](w); e = sum(h for h, g in w)
    moves = ns["word_of"](arr)
    if moves is None:
        print("node limit"); continue
    total = ns["lift_of"](n, moves); l = ns["afflen"](total); L = a * b - e
    typ = ["L" if d < 0 else "R" for d in total]
    tok = list(range(n)); cur = list(total); prof = ""
    for mv in moves:
        s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
        before = ns["afflen"](cur)
        if right:
            t0, d0 = tok[ps[0]], cur[ps[0]]
            for i in range(3):
                tok[ps[i]] = tok[ps[i + 1]]; cur[ps[i]] = cur[ps[i + 1]] + 1
            tok[ps[3]] = t0; cur[ps[3]] = d0 - 3
            sym = "h" if typ[t0] == "R" else "H"
        else:
            t0, d0 = tok[ps[3]], cur[ps[3]]
            for i in range(3, 0, -1):
                tok[ps[i]] = tok[ps[i - 1]]; cur[ps[i]] = cur[ps[i - 1]] - 1
            tok[ps[0]] = t0; cur[ps[0]] = d0 + 3
            sym = "v" if typ[t0] == "L" else "V"
        ch = before - ns["afflen"](cur)
        prof += sym if ch == 3 else ("[%s%+d]" % (sym, -ch))
    print("e=%2d W=%2d lift+%d  %s   %s" % (e, 3 * len(moves) - L, l - L, prof, "".join("%d%d " % (h, g) for h, g in w)))
