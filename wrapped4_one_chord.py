"""Shortest words for a rotation with one transposition and both band widths >= 3."""
from random import Random

from wrapped4_general import shifted
from wrapped4_growth import inflate_word, inflated_permutation, supported_gaps
from wrapped4_rotation_words import parity_bound
from wrapped4_single_site import turn

SEEDS = {
    (3, 3, 1): (4, -2, -1, 5),
    (3, 3, 2): (2, -6, -1, -6),
    (3, 3, 3): (-1, 3, 3, 1),
    (4, 3, 1): (5, -2, 3, 4, 3),
    (4, 3, 2): (-3, 5, 2, 6, -1),
    (4, 3, 3): (-4, 3, 5, -3, 2),
    (4, 4, 1): (6, 5, 4, 2, -7),
    (4, 4, 2): (-7, 4, -7, -1, -2),
    (4, 4, 3): (-7, -8, 5, -8, -2),
    (4, 4, 4): (4, 3, 2, -5, 2),
    (5, 3, 1): (-6, -8, -4, 5, 5, -1),
    (5, 3, 2): (-2, 7, 7, 3, 4, -1),
    (5, 3, 3): (-4, -6, -8, -5, -3, -2),
    (5, 3, 4): (-3, -4, 8, -4, 1, -2),
    (5, 4, 1): (-7, -9, -1, -5, 7, 6, -2),
    (5, 4, 2): (-8, -2, -9, 6, -9, 5, -2),
    (5, 4, 3): (8, -4, -5, -7, -1, -8, 4),
    (5, 4, 4): (-9, 3, -8, -7, -9, -2, 8),
    (5, 5, 1): (8, 7, -10, -1, -4, -5, 8, 7),
    (5, 5, 2): (-3, -4, -9, 1, 10, 7, 6, -3),
    (5, 5, 3): (8, 7, -4, -9, -10, -5, 8, 7),
    (5, 5, 4): (-1, -3, -6, -7, 10, 9, 5, 4),
    (5, 5, 5): (-1, 9, 8, 4, 3, -10, -2, -5),
}


def physical(n, b, i, j):
    p = [(v+b) % n for v in range(n)]
    p[i], p[j] = p[j], p[i]
    return p


def conjugate(p, k):
    n = len(p)
    return [(p[(i-k) % n]+k) % n for i in range(n)]


def shortest_word(n, b, i, j):
    if not 3 <= b <= n-3 or not 0 <= i < n or not 0 <= j < n or i == j:
        raise ValueError("Both band widths must be at least three and sites distinct.")
    a = n-b
    a0, b0 = 3+a % 3, 3+b % 3
    if b0 > a0:
        word = shortest_word(n, a, -i % n, -j % n)
        return [-(1 if v>0 else -1)*(1+(-abs(v)-2) % n) for v in word]
    s = a0+b0
    gaps = [(j-i-1) % n, (i-j-1) % n]
    residual = [v % 3 for v in gaps]
    keep = (s-2-sum(residual))//3
    for h in range(2):
        take = min(keep, gaps[h]//3)
        residual[h] += 3*take
        keep -= take
    assert keep == 0
    at = 1+residual[0]
    seed = physical(s,b0,0,at)
    word = SEEDS[a0,b0,min(at,s-at)]
    if 2*at > s:
        word = shifted(word,at,s)
    word = list(word)
    cuts = supported_gaps(seed,b0,word)
    packets = []
    left = (b-b0)//3
    for h, (right_cuts,left_cuts) in enumerate(cuts):
        number = (gaps[h]-residual[h])//3
        use = min(left,number)
        packets += [(left_cuts[0],-1)]*use + [(right_cuts[0],1)]*(number-use)
        left -= use
    assert left == 0
    answer = inflate_word(s,b0,word,packets)
    grown = inflated_permutation(seed,b0,packets)
    desired = physical(n,b,i,j)
    delta = next(k for k in range(n) if conjugate(grown,k) == desired)
    assert len(answer) == parity_bound(a*b-1)
    return list(shifted(answer,delta,n))


def verify():
    assert len(SEEDS) == 23
    for (a,b,d), word in SEEDS.items():
        original = physical(a+b,b,0,d)
        assert len(word) == parity_bound(a*b-1)
        assert all(right and left for right,left in supported_gaps(original,b,word))
        for v in word:
            turn(original,abs(v)-1,4,1 if v>0 else -1)
        assert original == list(range(a+b))
    rng = Random(49571)
    cases = 0
    for n in range(6,45):
        for b in range(3,n-2):
            ds = range(1,n//2+1) if n<=20 else (1,n//2,rng.randrange(1,n))
            for d in ds:
                i = rng.randrange(n)
                j = (i+d) % n
                p = physical(n,b,i,j)
                for v in shortest_word(n,b,i,j):
                    turn(p,abs(v)-1,4,1 if v>0 else -1)
                assert p == list(range(n))
                cases += 1
    print(f"Verified all 23 shortest seeds, both insertion directions, and {cases} grown words.")


if __name__ == "__main__":
    verify()
