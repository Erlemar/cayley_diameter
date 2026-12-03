"""Sharp cap for one intermediate row and a common three-divisible maximum."""

from collections import Counter
from random import Random

from wrapped4_bridge import apply_affine, growth, source_from_code
from wrapped4_general import outgoing_counts, shifted
from wrapped4_one_residue import local_correction, templates
from wrapped4_residue_layers import clipped_mixed_word


# The original pivot at site 5 moves one place to its right. Then the
# pivot at 5-d rotates left. Each listed word has exactly that position action.
FOLLOW = {
    1: (-7,-5,6,7),
    2: (3,3,-4,-3),
    3: (-5,3,4,-5),
}


def absorbed_word(code):
    n,maximum = len(code),max(code)
    exceptional = [i for i,v in enumerate(code) if v % 3]
    if (n < 12 or maximum % 3 or len(exceptional) != 1 or
        any(v not in (0,maximum) and i not in exceptional for i,v in enumerate(code))):
        raise ValueError("Expected one exceptional row and a common divisible maximum")
    special = exceptional[0]
    zeros = [i for i,v in enumerate(code) if v == 0]
    if len(zeros) < 8 or code[special] % 3 != 1:
        raise ValueError("The absorbed construction uses eight zeros and residue one")
    # If three consecutive zeros are present the whole sweep uses no bridge cost.
    for s in zeros:
        if not code[(s+1) % n] and not code[(s+2) % n]:
            seed = next(seed for seed in templates() if seed.width == 3)
            return clipped_mixed_word(code,maximum,s,seed,(0,0))
    distance = next(d for d in (1,2,3) if code[(special-d) % n] == maximum)
    forbidden = {(special-d) % n for d in range(distance+1)}
    gaps = [(zeros[(i+1) % len(zeros)]-site-1) % n for i,site in enumerate(zeros)]
    for i,site in enumerate(zeros):
        layout = tuple(gaps[(i+j) % len(zeros)] for j in (-1,0,1,2))
        for seed in templates():
            deltas = growth(seed,layout)
            if deltas is None:
                continue
            start = site-seed.gaps[0]
            width = seed.width+sum(deltas)
            if any((start+j) % n in forbidden for j in range(width)):
                continue
            word = clipped_mixed_word(code,maximum,start,seed,deltas)
            # At its last lap the exceptional row acts at its original site
            # translated by three for each preceding lap.
            pivot = special+code[special]-1
            original = local_correction(pivot,1,n)+[(pivot-distance) % n+1]
            at = next(j for j in range(len(word)) if word[j:j+6] == original)
            return word[:at]+list(shifted(FOLLOW[distance],pivot-5,n))+word[at+6:]
    raise AssertionError("The six-zero segment has no protected bridge")


def scalar_check():
    # The constant-183 theorem bounds the finite part. The compressed
    # winding is z+1-M. At winding one all h lower fixeds share a gap.
    cases = Counter()
    for n in range(21,183):
        three_cap = 3*((n*n//4+4)//3)
        for M in range(3,n,3):
            for z in range(M,n-1):
                t = z+1-M
                for h in range(1,M):
                    r = h % 3
                    if not r:
                        continue
                    L = M*(n-z-1)+h
                    if 3*z > 2*n or (t == 1 and h >= 2):
                        cases['packet'] += 1
                        continue
                    if z < 6:
                        # The padded double shuffle has excess at most eight.
                        price = 24
                    else:
                        price = 6
                    price += 14 if r == 1 else 10
                    if L+price <= three_cap:
                        cases['single bridge'] += 1
                        continue
                    assert r == 1 and z >= 8 and L+14 <= three_cap,(n,M,z,h)
                    cases['absorbed correction'] += 1
    return cases


def verify():
    for d,word in FOLLOW.items():
        first = list(range(11))
        first[5],first[6] = first[6],first[5]
        assert apply_affine(range(11),word) == apply_affine(first,[6-d])
    rng = Random(63165)
    cases = turns = 0
    for n in range(17,69):
        for j in range(15):
            # Alternating starts force both the seam and the absorbed branch.
            if j < 5:
                bits = [i % 2 for i in range(n)]
            else:
                bits = [0]*n
                for i in rng.sample(range(n),rng.randrange(2,n-8+1)):
                    bits[i] = 1
            if bits.count(0) < 8:
                continue
            M = 3*rng.randrange(1,12)
            code = [M*v for v in bits]
            positive = [i for i,v in enumerate(code) if v]
            at = rng.choice(positive)
            code[at] = 3*rng.randrange(M//3)+1
            source = source_from_code(code)
            word = absorbed_word(code)
            assert outgoing_counts(source) == code
            assert apply_affine(source,word) == list(range(n))
            assert 3*len(word) <= sum(code)+14
            cases += 1
            turns += len(word)
    print(cases,"affine words,",turns,"turns")
    print("All bounded scalar tuples:",dict(scalar_check()))


if __name__ == "__main__":
    verify()
