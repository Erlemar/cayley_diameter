"""Is the remainder of the retyped lap route a problem on a line?  For a tight ring and every retyping with a block:
build y (Lemma 23), cut the ring on the right of the block, check that no token has to cross the cut, and compare
the exact ring distance d(y) (tight3.exe) with the least number of monotone moves on the line (segcost.exe line).
usage: retyped_line.py ringspec [p]"""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
ns3 = g["ns3"]; nsd = g["nsd"]


def line_of(n, y, typ):
    """cut on the right of a block R L L L; returns (line ranks, largest displacement) or None"""
    best = None
    for s in range(n):
        if typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L":
            base = (s + 4) % n
            rk = [None] * n; mx = 0
            for P in range(n):
                i = (P - base) % n; t = (y[P] - base) % n
                rk[i] = t; mx = max(mx, abs(t - i))
            if best is None or mx < best[1]:
                best = (rk, mx, s)
    return best


def main():
    body, rep = (sys.argv[1].split("x") + ["1"])[:2]
    w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
    a = len(w); b = sum(x[1] for x in w); n = a + b
    p = int(sys.argv[2]) if len(sys.argv) > 2 else (b - 4) // 3
    seq, disp = nsd["ring_disp"](w)
    arr = [(q + disp[q]) % n for q in range(n)]
    Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
    same = 0; diff = 0; cross = 0; rows = []
    for pr in Rpos:
        for pl in Lpos:
            typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
            lefts = [q for q in range(n) if typ[q] == "L"]
            y = g["remainder"](n, arr, lefts, p)
            if y is None:
                continue
            ln = line_of(n, y, typ)
            if ln is None:
                continue
            Ly, dy, _ = ns3["exact3"](y)
            rk, mx, s = ln
            out = subprocess.run([W + "segcost2.exe", "line", ",".join(map(str, rk)), str(dy + 4)], capture_output=True, text=True).stdout
            M = int(out.split()[0].split("=")[1])
            if mx >= n // 2:
                cross += 1
            if M == dy:
                same += 1
            else:
                diff += 1
            rows.append((pr, pl, dy, M, mx))
    print("ring %s a=%d b=%d p=%d: retypings with a block %d; line cost equal to the ring distance: %d, different: %d; a token far from its place on the line: %d" % (sys.argv[1], a, b, p, len(rows), same, diff, cross))
    for r in rows:
        if r[2] != r[3]:
            print("   rho at %d, lambda at %d: ring distance %d, line %d, largest displacement on the line %d" % r)


main()
