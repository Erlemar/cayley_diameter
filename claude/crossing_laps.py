"""Words of letters (h; g) that are NOT valid ring words: some right-mover overtakes its right neighbour (same-type
crossing).  Does the retyped lap route (Lemma 23) stay within D(n) = floor((floor(n^2/4)+4)/3), and how far is it
from the exact distance?  Exact distances by tight3.exe.  Light: n <= 16 only.
usage: crossing_laps.py a b count seed [hmax = 3]"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}
exec(compile(src, "retyped_laps", "exec"), g)
ring_disp = g["nsd"]["ring_disp"]; exact3 = g["ns3"]["exact3"]; remainder = g["remainder"]
a, b, count, seed = map(int, sys.argv[1:5])
hmax = int(sys.argv[5]) if len(sys.argv) > 5 else 3
n = a + b; rng = random.Random(seed)
Dn = ((n * n) // 4 + 4) // 3


def crossings(seq, disp):
    """same-type and mixed inversions of the affine permutation q -> q + disp[q]"""
    rr = ll = rl = 0
    for i in range(n):
        for j in range(n):
            for k in (-2, -1, 0, 1, 2):
                jj = j + k * n
                if jj <= i:
                    continue
                if i + disp[i] > jj + disp[j]:
                    if seq[i] == seq[j]:
                        if seq[i] == "R": rr += 1
                        else: ll += 1
                    else:
                        rl += 1
    return rr, ll, rl


over_pairs = []
cs = {}


def disp_c(seq, disp, q):
    return cs[q]


done = 0; over = 0; tries = 0
print("type (%d,%d), n = %d, D(n) = %d" % (a, b, n, Dn))
while done < count and tries < 2000000:
    tries += 1
    hs = [rng.choice(range(1, hmax + 1)) for _ in range(a)]
    cuts = sorted(rng.randint(0, b) for _ in range(a - 1)); gs = [y - x for x, y in zip([0] + cuts, cuts + [b])]
    if max(gs) > 3:
        continue
    w = [(hs[k], gs[k]) for k in range(a)]
    seq, disp = ring_disp(w)
    cs.clear(); cs.update({q: disp[q] for q in range(n) if seq[q] == 'R'})
    # overtakes among right-movers: the one behind passes strictly more left-movers beyond the one in front
    Rp = [q for q in range(n) if seq[q] == "R"]; pre = [0] * (n + 1)
    for q in range(n):
        pre[q + 1] = pre[q] + (seq[q] == "L")
    for i in Rp:
        for j in Rp:
            if i == j:
                continue
            between = pre[j] - pre[i] if j > i else b - (pre[i] - pre[j])
            if disp_c(seq, disp, i) - between > disp_c(seq, disp, j):
                over_pairs.append((i, j))
    for i, j in over_pairs:
        disp[i] += 1; disp[j] -= 1
    over_pairs.clear()
    arr = [(q + disp[q]) % n for q in range(n)]
    if sorted(arr) != list(range(n)):
        continue
    rr, ll, rl = crossings(seq, disp)
    if rr + ll == 0:
        continue
    Lx, dx, _ = exact3(arr)
    lift = rr + ll + rl
    p = (b - 4) // 3 if b % 3 == 1 else (b - 5) // 3 if b % 3 == 2 else (b - 3) // 3
    Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
    best = None; nch = 0; inb = 0; plain = None
    typs = [(None, None, list(seq))]
    for pr in Rpos:
        for pl in Lpos:
            typ = list(seq); typ[pr] = "L"; typ[pl] = "R"; typs.append((pr, pl, typ))
    for pr, pl, typ in typs:
        if not any(typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L" for s in range(n)):
            continue
        lefts = [q for q in range(n) if typ[q] == "L"]
        y = remainder(n, arr, lefts, p)
        if y is None:
            continue
        Ly, dy, _ = exact3(y)
        if dy is None:
            continue
        tot = dy + p * a; nch += 1; inb += tot <= Dn
        if pr is None:
            plain = tot
        if best is None or tot < best:
            best = tot
    done += 1
    flag = "" if best is not None and best <= Dn else "   <== OVER D(n)"
    over += bool(flag)
    print("%s  rr=%d ll=%d lift=%d L=%d d=%s | laps: plain %s best %s gap %s choices %d within D %d%s" % (
        ",".join("%d%d" % t for t in w), rr, ll, lift, Lx, dx, plain, best, None if best is None else best - dx, nch, inb, flag), flush=True)
print("words %d, lap route over D(n): %d" % (done, over))
