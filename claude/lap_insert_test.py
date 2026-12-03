"""Lap insertion (Lemma 22), tested on real tokens.
x = tight ring, y = its remainder after p laps of left jumps (3p = a - s).  Take an optimal word v of y (tight2.exe),
look for a moment where the right-movers stand in their original cyclic order and some left-mover has three
right-movers on its left, insert p laps there (every left-mover jumps left over the three tokens on its left, in
order round the ring), rotate the rest of v by -3p, and replay the result on x.
usage: lap_insert_test.py a b count seed [smax=9]"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "thin_remainder.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns2 = {}; exec(compile(src, "thin_remainder", "exec"), ns2)
ns = ns2["ns"]
src3 = open(W + "lift_stats.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns3 = {}; exec(compile(src3, "lift_stats", "exec"), ns3)


def types_of(arr):
    n = len(arr); e = [(arr[p] - p) % n for p in range(n)]; K = sum(e) // n
    order = sorted(range(n), key=lambda p: -e[p]); typ = ["R"] * n
    for p in order[:K]:
        typ[p] = "L"
    return typ


def apply(tok, mv, n):
    s0 = int(mv[:-1]); right = mv[-1] == "L"; ps = [(s0 + i) % n for i in range(4)]
    if right:
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = tok[ps[1]], tok[ps[2]], tok[ps[3]], tok[ps[0]]
    else:
        tok[ps[0]], tok[ps[1]], tok[ps[2]], tok[ps[3]] = tok[ps[3]], tok[ps[0]], tok[ps[1]], tok[ps[2]]


def cyc_order_ok(tok, typ, n):
    rs = [t for t in tok if typ[t] == "R"]            # right-mover tokens in position order
    orig = sorted(rs)                                  # original order = by starting position
    i = rs.index(orig[0])
    return rs[i:] + rs[:i] == orig


def one_lap(tok, typ, n):
    """b left jumps; returns the moves or None"""
    start = None
    for p in range(n):
        if typ[tok[p]] == "L" and all(typ[tok[(p - i) % n]] == "R" for i in (1, 2, 3)):
            start = p; break
    if start is None:
        return None
    moves = []; b = sum(1 for t in tok if typ[t] == "L")
    lefts = [tok[(start + i) % n] for i in range(n) if typ[tok[(start + i) % n]] == "L"]   # in order going right
    for L in lefts:
        p = tok.index(L)
        if not all(typ[tok[(p - i) % n]] == "R" for i in (1, 2, 3)):
            return None
        mv = "%dR" % ((p - 3) % n); apply(tok, mv, n); moves.append(mv)
    assert len(moves) == b
    return moves


def main():
    a, b, count, seed = (int(x) for x in sys.argv[1:5]); smax = int(sys.argv[5]) if len(sys.argv) > 5 else 9
    rng = random.Random(seed); n = a + b
    cases = 0; with_moment = 0; ok = 0; bad = 0; nomoment = 0; otherlift = 0
    for it in range(count):
        w = ns["random_ring"](a, b, rng); arr_x = ns["build"](w)
        for s in range(1, min(smax, a - 1) + 1):
            if (a - s) % 3:
                continue
            r = ns2["remainder"](w, s)
            if r is None:
                continue
            arr_y = r[0]; p = (a - s) // 3
            v = ns3["word_of"](arr_y)
            if v is None:
                continue
            cases += 1
            typ = []                                   # types of the ring pattern (the same for x and y)
            for k in range(a - 1, -1, -1):
                typ.append("R"); typ.extend(["L"] * w[k][1])
            tok = list(range(n)); done = False
            total = ns3["lift_of"](n, v)
            minimal = all((total[q] >= 0) if typ[q] == "R" else (total[q] <= 0) for q in range(n))
            if not minimal:
                otherlift += 1
                continue
            for cut in range(len(v) + 1):
                if cut > 0:
                    apply(tok, v[cut - 1], n)
                if not cyc_order_ok(tok, typ, n):
                    continue
                t2 = list(tok); laps = []; good = True
                for q in range(p):
                    mv = one_lap(t2, typ, n)
                    if mv is None:
                        good = False; break
                    laps += mv
                if not good:
                    continue
                rest = ["%d%s" % ((int(m[:-1]) - 3 * p) % n, m[-1]) for m in v[cut:]]
                word = v[:cut] + laps + rest
                # replay on x: arr_x[p] = target of the token at p
                cur = list(arr_x)
                for m in word:
                    apply(cur, m, n)
                with_moment += 1; done = True
                if cur == list(range(n)) and len(word) == len(v) + p * b:
                    ok += 1
                else:
                    bad += 1
                break
            if not done:
                nomoment += 1
    print("a=%d b=%d: pairs (ring, s) %d (word of y outside the minimal lift: %d); with a usable moment %d (none: %d); x sorted by the combined word in d(y) + p b moves: %d, failures %d" % (a, b, cases, otherlift, with_moment, nomoment, ok, bad))


main()
