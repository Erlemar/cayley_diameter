"""Token deletion test for rings.  For a tight ring x of type (a, b): delete three consecutive right-movers (the
ring y of type (a-3, b)) or three consecutive left-movers (type (a, b-3)), in the lift of x, and compare the
exact distances: is d(x) <= d(y) + b (resp. + a)?  The budget floor((ab+4)/3) drops by exactly b (resp. a).
usage: deletion_test.py a b count seed [maxnodes]     (or: deletion_test.py spec ringspec [maxnodes])"""
import random, sys
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "tight_exact.py", encoding="utf-8").read().replace("\nmain()\n", "\n")
ns = {}; exec(compile(src, "tight_exact", "exec"), ns)
src3 = open(W + "exact3.py", encoding="utf-8").read()
ns3 = {"__name__": "exact3"}; exec(compile(src3, "exact3", "exec"), ns3)
ns["exact"] = lambda arr, maxnodes: ns3["exact3"](arr, maxnodes)[:2]      # corrected solver (tight3.exe)


def ring_disp(w):
    """start sequence (types), displacement of every token in the ring lift"""
    a = len(w); b = sum(g for h, g in w); n = a + b
    seq = []
    for k in range(a - 1, -1, -1):
        seq.append("R"); seq.extend(["L"] * w[k][1])
    hs = []
    for k in range(a - 1, -1, -1):
        hs.append(w[k][0])
    skipped = [0] * n; disp = [0] * n; ri = 0
    for p in range(n):
        if seq[p] == "R":
            h = hs[ri]; ri += 1; cnt = 0; q = p
            while cnt < h:
                q = (q - 1) % n
                if seq[q] == "L":
                    skipped[q] += 1; cnt += 1
            disp[p] = b - h
    for p in range(n):
        if seq[p] == "L":
            disp[p] = -(a - skipped[p])
    return seq, disp


def collapse(n, disp, dele):
    """delete the tokens at the start positions in dele from the lift; returns the target array of the smaller ring"""
    m = n - len(dele); starts = sorted(dele); ends = [p + disp[p] for p in dele]
    arr = [None] * m; tot = 0
    for q in range(n):
        if q in dele:
            continue
        P = q; T = q + disp[q]
        P2 = P - sum((P - p) // n + 1 for p in starts)
        T2 = T - sum((T - t) // n + 1 for t in ends)
        tot += T2 - P2
        assert arr[P2 % m] is None
        arr[P2 % m] = T2 % m
    assert tot == 0, tot
    assert sorted(arr) == list(range(m))
    return arr


def test(w, maxnodes, verbose=True):
    a = len(w); b = sum(g for h, g in w); n = a + b
    seq, disp = ring_disp(w)
    arr = [(p + disp[p]) % n for p in range(n)]
    L, d = ns["exact"](arr, maxnodes)
    Rpos = [p for p in range(n) if seq[p] == "R"]; Lpos = [p for p in range(n) if seq[p] == "L"]
    resR = []; resL = []
    for i in range(a):
        dele = {Rpos[i], Rpos[(i + 1) % a], Rpos[(i + 2) % a]}
        Ly, dy = ns["exact"](collapse(n, disp, dele), maxnodes)
        resR.append(None if dy is None else dy + b - d)
    for j in range(b):
        dele = {Lpos[j], Lpos[(j + 1) % b], Lpos[(j + 2) % b]}
        Ly, dy = ns["exact"](collapse(n, disp, dele), maxnodes)
        resL.append(None if dy is None else dy + a - d)
    if verbose:
        print("%-40s a=%d b=%d L=%d d=%d W=%d   d(y)+b-d(x) over the %d triples of right-movers: %s   d(y)+a-d(x) over left-movers: %s" % (
            ",".join("%d%d" % t for t in w), a, b, L, d, 3 * d - L, a, " ".join(map(str, resR)), " ".join(map(str, resL))), flush=True)
    return d, resR, resL


def main():
    if sys.argv[1] == "spec":
        body, rep = (sys.argv[2].split("x") + ["1"])[:2]
        w = [(int(t[0]), int(t[1])) for t in body.split(",")] * int(rep)
        test(w, int(sys.argv[3]) if len(sys.argv) > 3 else 200000000); return
    a, b, count, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    maxnodes = int(sys.argv[5]) if len(sys.argv) > 5 else 200000000
    rng = random.Random(seed); worstR = 99; worstL = 99; bestR = -99; bestL = -99; noR = 0; noL = 0
    for it in range(count):
        w = ns["random_ring"](a, b, rng)
        d, resR, resL = test(w, maxnodes)
        vr = [v for v in resR if v is not None]; vl = [v for v in resL if v is not None]
        if vr:
            worstR = min(worstR, min(vr)); bestR = max(bestR, max(vr)); noR += (max(vr) < 0)
        if vl:
            worstL = min(worstL, min(vl)); bestL = max(bestL, max(vl)); noL += (max(vl) < 0)
    print("rings %d: right-mover triples: values from %d to %d, rings where every triple fails: %d; left-mover triples: from %d to %d, rings where every triple fails: %d" % (count, worstR, bestR, noR, worstL, bestL, noL))


main()
