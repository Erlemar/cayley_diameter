"""Draw a monotone word as a tiling of the crossing grid.

usage: tiling_view.py "p0,p1,..." "5R 11L 8L* ..."      (word as printed by mono_one, stars optional)

Tokens are named by their start position.  Rows are the right-movers of the word's own lift, columns the
left-movers, both in start order.  Each cell (row token, column token) shows the index of the move that crossed
that pair: lower case letter = the row token jumped right (horizontal piece), upper case = the column token
jumped left (vertical piece).  '.' = the pair never crossed (a bump).  Crossings between two tokens of the same
type and phantom crossings are listed below the grid.
"""
import sys


def t_of(tgt, q):
    n = len(tgt)
    return tgt[q % n] + n * (q // n)


def main():
    arr = [int(v) for v in sys.argv[1].split(",")]
    word = []
    for m in sys.argv[2].split():
        m = m.rstrip("*")
        word.append((int(m[:-1]), 0 if m[-1] in "Ll" else 1))
    n = len(arr)
    tgt = list(range(n))
    for (s, d) in reversed(word):
        vals = [t_of(tgt, s + i) for i in range(4)]
        new = [vals[3], vals[0], vals[1], vals[2]] if d == 0 else [vals[1], vals[2], vals[3], vals[0]]
        for i in range(4):
            q = s + i
            tgt[q % n] = new[i] - n * (q // n)
    assert [v % n for v in tgt] == arr, "word does not sort this permutation"
    disp = [tgt[p] - p for p in range(n)]
    typ = ["R" if disp[p] > 0 else ("L" if disp[p] < 0 else "0") for p in range(n)]
    # tokens tracked by start position; pos[q] = (start position, period shift)
    cur = [(p, 0) for p in range(n)]          # token at position p (period 0)

    def tok(q):
        p, k = cur[q % n]
        return (p, k + q // n)

    def settok(q, t):
        cur[q % n] = (t[0], t[1] - q // n)

    cross = {}
    extra = []
    labels = "123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
    for idx, (s, d) in enumerate(word):
        toks = [tok(s + i) for i in range(4)]
        vals = [t_of(tgt, s + i) for i in range(4)]
        if d == 0:
            jumper, passed = 0, [1, 2, 3]
        else:
            jumper, passed = 3, [0, 1, 2]
        for i in passed:
            a, b = toks[jumper][0], toks[i][0]
            ta, tb = typ[a], typ[b]
            real = (vals[jumper] > vals[i]) if d == 0 else (vals[i] > vals[jumper])
            key = None
            if ta == "R" and tb == "L":
                key = (a, b)
            elif ta == "L" and tb == "R":
                key = (b, a)
            if key is not None and real:
                cross.setdefault(key, []).append((idx, d))
            else:
                extra.append((idx, "jump right" if d == 0 else "jump left", a, ta, b, tb, "real" if real else "PHANTOM"))
        new_t = [toks[1], toks[2], toks[3], toks[0]] if d == 0 else [toks[3], toks[0], toks[1], toks[2]]
        new_v = [vals[1], vals[2], vals[3], vals[0]] if d == 0 else [vals[3], vals[0], vals[1], vals[2]]
        for i in range(4):
            q = s + i
            settok(q, new_t[i])
            tgt[q % n] = new_v[i] - n * (q // n)
    assert tgt == list(range(n))
    rows = [p for p in range(n) if typ[p] == "R"]
    cols = [p for p in range(n) if typ[p] == "L"]
    print("lift displacement:", disp)
    print("moves are numbered 1..%d (then a, b, c ...); lower case in a cell = horizontal piece, digit/upper = see legend" % len(word))
    print("      " + " ".join("%3d" % c for c in cols))
    for r in rows:
        line = []
        for c in cols:
            if (r, c) in cross:
                idx, d = cross[(r, c)][0]
                ch = labels[idx % len(labels)]
                line.append(" %s%s " % (ch, "-" if d == 0 else "|"))
            else:
                line.append("  . ")
        print("R%3d %s   (disp %+d)" % (r, "".join(line), disp[r]))
    print("columns: displacement", [disp[c] for c in cols])
    print("legend: 'x-' cell covered by move x as part of a right jump of the row token; 'x|' as part of a left jump of the column token")
    print("other crossings:")
    for e in extra:
        print("  move %s (%s): token %d(%s) with token %d(%s)  %s" % (labels[e[0] % len(labels)], e[1], e[2], e[3], e[4], e[5], e[6]))


main()
