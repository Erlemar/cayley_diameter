"""The line of the retyped remainder, built letter by letter with the rules of the stream model, and compared with
the remainder y of Lemma 23 computed from the ring.

Model letters (read from the right, each puts tokens at the left end):
  ("std", h, g)        right-mover that passes its 4 - h nearest left-typed tokens, with g own left-movers
  ("late", h, g)       the same, but its own left-movers end on the right of the lowest left-mover present
  ("lam", h, g, ov)    the same as std, but the right-mover ends on the right of the next ov right-movers
Start: three left-typed tokens (the block).
Flat context (letters q-1 .. q+4 of the ring all (1;1), rho* = R_q, lambda* = the left-mover after R_(q+1)):
  start block, ("std",1,0) for R_(q-1), the letters R_(q-2), ..., R_(q+5) of the ring as they are, R_(q+4) = ("std",1,1),
  then ("late",1,1), ("std",0,1), ("lam",0,0,1), ("std",1,0).
usage: line_model.py a0 b0 count seed       (random rings of type (a0, b0) with (1;1)^6 inserted)"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_line2.py", encoding="utf-8").read()
g2 = {"__name__": "retyped_line2"}; exec(compile(src, "retyped_line2", "exec"), g2)
g = g2["g"]; nsd = g2["nsd"]; ns = g2["ns"]
T = 4


def build(letters):
    """returns list of (type, rank) from left to right"""
    key = [1000.0, 1001.0, 1002.0]; ty = [1, 1, 1]; lo = 0.0
    for let in letters:
        kind, h, gg = let[0], let[1], let[2]; code = T - h
        ex = sorted(k for k, t in zip(key, ty) if t)
        lo -= 100.0
        if kind == "late":
            # own left-movers just above the lowest left-mover present
            base = ex[0]; nxt = min([k for k in key if k > base] + [base + 1.0])
            own = [base + (nxt - base) * (i + 1) / (gg + 1.0) for i in range(gg)]
        else:
            own = [lo + i for i in range(gg)]
        lk = sorted(own + ex)
        assert code <= len(lk), "not enough left-movers"
        if code == 0:
            rkey = lo - 1.0
        else:
            aa = lk[code - 1]; above = [k for k in key + own if k > aa]
            bb = min(above) if above else aa + 1.0
            rkey = (aa + bb) / 2.0
        if kind == "lam":
            ov = let[3]
            rs = sorted(k for k, t in zip(key, ty) if not t and k > rkey)
            assert len(rs) >= ov
            tgt = rs[ov - 1]; above = [k for k in key + own if k > tgt]
            bb = min(above) if above else tgt + 1.0
            rkey = (tgt + bb) / 2.0
        key = [rkey] + own + key; ty = [0] + [1] * gg + ty
    m = len(key)
    return [(ty[i], sum(1 for k in key if k < key[i])) for i in range(m)]


def main():
    a0, b0, count, seed = map(int, sys.argv[1:5]); rng = random.Random(seed); done = 0; same = 0
    OFFSET = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    while done < count:
        w0 = ns["random_ring"](a0, b0, rng); k = rng.randrange(a0); m = 6
        w = w0[:k] + [(1, 1)] * m + w0[k:]; a = len(w)
        if not all(ns["tight"](w[i - 1], w[i]) for i in range(a)):
            continue
        b = sum(x[1] for x in w); n = a + b
        if b % 3 != 1:
            raise SystemExit("b0 + 6 must be 1 mod 3")
        p = (b - 4) // 3
        seq, disp = nsd["ring_disp"](w)
        arr = [(q + disp[q]) % n for q in range(n)]
        Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
        lo = a - 1 - (k + m - 1); qi = lo + 1; pr = Rpos[qi]
        first = min(range(b), key=lambda mm: (Lpos[mm] - pr) % n); pl = Lpos[(first + OFFSET) % b]
        typ = list(seq); typ[pr] = "L"; typ[pl] = "R"
        lefts = [q for q in range(n) if typ[q] == "L"]
        y = g["remainder"](n, arr, lefts, p)
        s = (pr - 2) % n          # block = positions pr-1, pr, pr+1; the right-typed token before it at pr-2
        assert typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L"
        base = (s + 4) % n
        truth = [(1 if typ[(base + i) % n] == "L" else 0, (y[(base + i) % n] - base) % n) for i in range(n)]
        # model letters: position-order letters of the ring, index i has letter w[a-1-i]
        letp = [w[a - 1 - i] for i in range(a)]
        letters = [("std", 1, 0)]
        for d in range(2, a - 4 + 1):                 # R_(q-2), ..., going left around the ring up to R_(q+5) and R_(q+4)
            h, gg = letp[(qi - d) % a]; letters.append(("std", h, gg))
        if OFFSET == 1:
            letters += [("late", 1, 1), ("std", 0, 1), ("lam", 0, 0, 1), ("std", 1, 0)]
        else:
            letters += [("late", 0, 1), ("lam", 0, 0, 1), ("std", 1, 0), ("std", 1, 1)]
        assert len(letters) == a, (len(letters), a)
        model = build(letters)
        ok = (model == truth)
        same += ok; done += 1
        if not ok:
            print("DIFFERENT for", ",".join("%d%d" % t for t in w)); print("  truth", truth); print("  model", model)
    print("rings %d, model line equal to the remainder: %d" % (done, same))


main()
