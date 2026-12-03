"""Letters of the inverse (and of the mirror image) of a ring with one left-mover in every gap.
For a ring x the inverse x^-1 is again a lift without same-type crossings; its right-movers are the left-movers of
x, standing where they end in x.  The mirror image exchanges left and right.  d is the same for all of them.
usage: inverse_word.py a count seed"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]
a, count, seed = map(int, sys.argv[1:4]); rng = random.Random(seed)


def word_of(n, types, disp):
    """ring word (letters (h; g) in ring order, left to right) of a lift given by types R/L and displacements"""
    Rpos = [q for q in range(n) if types[q] == "R"]; b = types.count("L")
    out = []
    for idx, q in enumerate(Rpos):
        nxt = Rpos[(idx + 1) % len(Rpos)]
        gq = (nxt - q - 1) % n
        out.append((b - disp[q], gq))
    return out


letters = {}
for it in range(count):
    hs = [rng.choice((1, 2)) for _ in range(a)]
    w = [(hs[a - 1 - k], 1) for k in range(a)]
    n = 2 * a
    seq, disp = nsd["ring_disp"](w)
    arr = [(x + disp[x]) % n for x in range(n)]
    # inverse: the token of x that starts at q ends at arr[q]; in x^-1 a token stands at arr[q] and moves by -disp[q]
    typ_inv = [None] * n; disp_inv = [0] * n
    for q in range(n):
        typ_inv[arr[q]] = "R" if seq[q] == "L" else "L"; disp_inv[arr[q]] = -disp[q]
    winv = word_of(n, typ_inv, disp_inv)
    # mirror image of the inverse: positions reversed, directions exchanged
    typ_m = [None] * n; disp_m = [0] * n
    for q in range(n):
        typ_m[(-q) % n] = "R" if typ_inv[q] == "L" else "L"; disp_m[(-q) % n] = -disp_inv[q]
    wm = word_of(n, typ_m, disp_m)
    for name, ww in (("inverse", winv), ("mirror of the inverse", wm)):
        for h, gg in ww:
            letters.setdefault(name, {}).setdefault((h, gg), 0)
            letters[name][(h, gg)] += 1
    if it < 3:
        print("needs %s: inverse word %s" % ("".join(map(str, hs)), " ".join("%d;%d" % t for t in winv)))
        print("            mirror of the inverse %s" % " ".join("%d;%d" % t for t in wm))
for name in letters:
    print("letters of the %s over %d rings: %s" % (name, count, ", ".join("(%d;%d): %d" % (h, gg, c) for (h, gg), c in sorted(letters[name].items()))))
