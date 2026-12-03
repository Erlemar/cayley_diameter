"""How many tight rings have, among their four images (the ring, its mirror image, its inverse, the mirror image of
the inverse), one whose word uses only the letters of a given alphabet?  d is the same for all four images.
usage: sym_cover.py a b count seed    (random tight rings of type (a, b))"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]; ns = g["ns"]
a, b, count, seed = map(int, sys.argv[1:5]); rng = random.Random(seed)


def word_of(n, types, disp):
    Rpos = [q for q in range(n) if types[q] == "R"]; nb = types.count("L")
    out = []
    for idx, q in enumerate(Rpos):
        nxt = Rpos[(idx + 1) % len(Rpos)]
        out.append((nb - disp[q], (nxt - q - 1) % n))
    return out


def mirror(n, types, disp):
    t2 = [None] * n; d2 = [0] * n
    for q in range(n):
        t2[(-q) % n] = "R" if types[q] == "L" else "L"; d2[(-q) % n] = -disp[q]
    return t2, d2


def inverse(n, types, disp):
    t2 = [None] * n; d2 = [0] * n
    for q in range(n):
        p = (q + disp[q]) % n
        t2[p] = "R" if types[q] == "L" else "L"; d2[p] = -disp[q]
    return t2, d2


def letters(word):
    return {(h - 1) * 3 + gg if 1 <= h <= 2 and 0 <= gg <= 2 else 99 for h, gg in word}


A2 = {1, 4}; A4 = {0, 1, 4, 5}
cnt = {"ring itself over (1;1),(2;1)": 0, "some image over (1;1),(2;1)": 0, "ring itself over the four letters": 0, "some image over the four letters": 0, "no image over the four letters": 0}
shown = 0
for it in range(count):
    w = ns["random_ring"](a, b, rng); n = a + b
    seq, disp = nsd["ring_disp"](w)
    imgs = [(list(seq), list(disp))]
    imgs.append(mirror(n, *imgs[0])); imgs.append(inverse(n, *imgs[0])); imgs.append(mirror(n, *imgs[2]))
    ls = [letters(word_of(n, t, d)) for t, d in imgs]
    if ls[0] <= A2:
        cnt["ring itself over (1;1),(2;1)"] += 1
    if any(x <= A2 for x in ls):
        cnt["some image over (1;1),(2;1)"] += 1
    if ls[0] <= A4:
        cnt["ring itself over the four letters"] += 1
    if any(x <= A4 for x in ls):
        cnt["some image over the four letters"] += 1
    else:
        cnt["no image over the four letters"] += 1
        if shown < 3:
            shown += 1; print("   not covered: %s" % " ".join("%d;%d" % t for t in w))
print("type (%d,%d), %d random tight rings: %s" % (a, b, count, "; ".join("%s: %d" % kv for kv in cnt.items())))
