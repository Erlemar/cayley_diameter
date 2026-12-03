"""Replay check of Lemma 23 on real tokens.  For random tight rings and random retypings with a block:
build the word  (p laps of right jumps in the retyped typing) + (a shortest word of the remainder y, moved by 3p),
apply it to the ring and check that everything is sorted and that the length is p a + d(y).
usage: lemma23_replay.py a b count seed"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
src = open(W + "retyped_laps.py", encoding="utf-8").read()
g = {"__name__": "retyped_laps"}; exec(compile(src, "retyped_laps", "exec"), g)
nsd = g["nsd"]; ns3 = g["ns3"]; ns = g["ns"]


def jump_right(tok, typ, pos, n):
    """the token at pos jumps over the next three; tok[position] = token id, typ[position] = type of the token there"""
    ps = [(pos + i) % n for i in range(4)]
    t0, y0 = tok[ps[0]], typ[ps[0]]
    for i in range(3):
        tok[ps[i]] = tok[ps[i + 1]]; typ[ps[i]] = typ[ps[i + 1]]
    tok[ps[3]] = t0; typ[ps[3]] = y0


def jump_left(tok, typ, pos, n):
    """the token at pos + 3 jumps left over the three before it"""
    ps = [(pos + i) % n for i in range(4)]
    t3, y3 = tok[ps[3]], typ[ps[3]]
    for i in range(3, 0, -1):
        tok[ps[i]] = tok[ps[i - 1]]; typ[ps[i]] = typ[ps[i - 1]]
    tok[ps[0]] = t3; typ[ps[0]] = y3


def lap(tok, typ, n):
    """one lap of right jumps: starts with a right-typed token that has three left-typed tokens on its right, then
    the right-typed tokens in their order to the left; returns the number of jumps, or None"""
    start = next((s for s in range(n) if typ[s] == "R" and typ[(s + 1) % n] == "L" and typ[(s + 2) % n] == "L" and typ[(s + 3) % n] == "L"), None)
    if start is None:
        return None
    a = sum(1 for t in typ if t == "R"); moves = 0; pos = start
    for k in range(a):
        if not (typ[pos] == "R" and typ[(pos + 1) % n] == "L" and typ[(pos + 2) % n] == "L" and typ[(pos + 3) % n] == "L"):
            return None
        jump_right(tok, typ, pos, n); moves += 1
        # the next right-typed token to the left
        q = (pos - 1) % n; steps = 0
        while typ[q] != "R" and steps < n:
            q = (q - 1) % n; steps += 1
        pos = q
    return moves


def main():
    a, b, count, seed = map(int, sys.argv[1:5]); rng = random.Random(seed); done = 0; good = 0
    while done < count:
        w = ns["random_ring"](a, b, rng); n = a + b
        seq, disp = nsd["ring_disp"](w)
        arr = [(q + disp[q]) % n for q in range(n)]
        Rpos = [q for q in range(n) if seq[q] == "R"]; Lpos = [q for q in range(n) if seq[q] == "L"]
        pr = rng.choice(Rpos); pl = rng.choice(Lpos)
        typ0 = list(seq); typ0[pr] = "L"; typ0[pl] = "R"
        if not any(typ0[s] == "R" and typ0[(s + 1) % n] == "L" and typ0[(s + 2) % n] == "L" and typ0[(s + 3) % n] == "L" for s in range(n)):
            continue
        p = rng.randrange(1, max(2, (b - 2) // 3 + 1))
        lefts = [q for q in range(n) if typ0[q] == "L"]
        y = g["remainder"](n, arr, lefts, p)
        Ly, dy, word = ns3["exact3"](y)
        # replay on the ring: token id = start position; target of token q is arr[q]
        tok = list(range(n)); typ = list(typ0); total = 0; ok = True
        for i in range(p):
            m = lap(tok, typ, n)
            if m is None:
                ok = False; break
            total += m
        if ok:
            for mv in word:
                s0 = (int(mv[:-1]) + 3 * p) % n
                if mv[-1] == "L":
                    jump_right(tok, typ, s0, n)
                else:
                    jump_left(tok, typ, s0, n)
                total += 1
            ok = all(arr[tok[P]] == P for P in range(n)) and total == p * a + dy
        done += 1; good += ok
        if not ok:
            print("FAILED:", ",".join("%d%d" % t for t in w), "rho", pr, "lambda", pl, "p", p)
    print("rings %d: word of p a + d(y) moves sorts the ring in %d cases" % (done, good))


main()
