"""Riding-block lemma, replay check (light).
Child: a circle of m sites.  Parent: the same circle with a contiguous block of 3a tokens inserted.
A child letter (j, +) takes the token at child site j to site j + 3 (the three others step back); (j, -) is its inverse.
Lift: if the four child sites are four consecutive parent sites, use the same parent move.  If the block lies strictly
inside the window, the pivot jumps a + 1 times (3 sites each) through the window and the block.
Claims checked on random words:
 (1) the parent restricted to the child sites equals the child after every letter;
 (2) the block stays contiguous and in order;
 (3) parent length = |W| + a * N, N = number of letters whose pivot passes the block;
 (4) the block moves one parent site against the pivot's direction at each such letter and never otherwise.
usage: riding_block.py trials maxm seed"""
import sys, random
T, MAXM, SEED = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rnd = random.Random(SEED)
def rot(P, q, d):
    n = len(P); i = [(q + k) % n for k in range(4)]
    if d > 0: P[i[0]], P[i[1]], P[i[2]], P[i[3]] = P[i[1]], P[i[2]], P[i[3]], P[i[0]]
    else: P[i[0]], P[i[1]], P[i[2]], P[i[3]] = P[i[3]], P[i[0]], P[i[1]], P[i[2]]
bad = 0; tot = 0; totN = 0
for t in range(T):
    m = rnd.randint(4, MAXM); a = rnd.randint(1, 2); B = 3 * a; n = m + B
    C = list(range(m)); rnd.shuffle(C)
    s = rnd.randint(0, m - 1)                      # block sits in front of child site s
    pos = [j if j < s else j + B for j in range(m)]
    blk = s                                        # parent site of the first block token
    P = [None] * n
    for j in range(m): P[pos[j]] = C[j]
    for k in range(B): P[(blk + k) % n] = ("B", k)
    L = rnd.randint(1, 60); plen = 0; N = 0; drift = 0
    for _ in range(L):
        j = rnd.randint(0, m - 1); d = rnd.choice((1, -1))
        w = [(j + k) % m for k in range(4)]; q = [pos[x] for x in w]
        # child move
        if d > 0: C[w[0]], C[w[1]], C[w[2]], C[w[3]] = C[w[1]], C[w[2]], C[w[3]], C[w[0]]
        else: C[w[0]], C[w[1]], C[w[2]], C[w[3]] = C[w[3]], C[w[0]], C[w[1]], C[w[2]]
        gaps = [(q[k + 1] - q[k]) % n for k in range(3)]
        if gaps == [1, 1, 1]:
            rot(P, q[0], d); plen += 1
        else:
            k = [i for i in range(3) if gaps[i] != 1]
            assert len(k) == 1 and gaps[k[0]] == B + 1
            k = k[0]; N += 1
            if d > 0:
                for i in range(a + 1): rot(P, (q[0] + 3 * i) % n, 1)
                pos[w[k]] = (pos[w[k]] + B) % n; blk = (blk - 1) % n; drift -= 1
            else:
                for i in range(a + 1): rot(P, (q[3] - 3 - 3 * i) % n, -1)
                pos[w[k + 1]] = (pos[w[k + 1]] - B) % n; blk = (blk + 1) % n; drift += 1
            plen += a + 1
        ok = all(P[pos[x]] == C[x] for x in range(m)) and all(P[(blk + i) % n] == ("B", i) for i in range(B))
        if not ok: bad += 1; break
    if plen != L + a * N: bad += 1
    if (blk - s) % n != drift % n: bad += 1
    tot += L; totN += N
print("trials %d, child letters %d, letters passing the block %d, failures %d" % (T, tot, totN, bad))
