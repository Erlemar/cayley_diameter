"""Construct a word within the sharp cap for a rotation with at most four changed sites."""

from collections import Counter
from functools import lru_cache
from pathlib import Path
import gzip
import random

from wrapped4_bridge import apply_affine
from wrapped4_general import insert_left, shifted, undo
from wrapped4_growth import inflate_word, inflated_permutation, supported_gaps


@lru_cache(None)
def bank():
    rows = {}
    with gzip.open(Path(__file__).with_name("four_mark_certificates.txt.gz"),"rt") as file:
        for row in file:
            mode,size,b,symbols,*moves = row.split()
            key = mode,int(size),int(b),tuple(int(c,36) for c in symbols)
            rows[key] = tuple(map(int,moves))
    return rows


def translate(s, shift):
    n = len(s)
    return tuple((s[i-shift]+shift) % n for i in range(n))


def lookup(mode, sigma, b):
    n = len(sigma)
    for shift in range(n):
        key = mode,n,b,translate(sigma,shift)
        if key in bank():
            return list(shifted(bank()[key],-shift,n))
    raise AssertionError("Missing finite certificate")


def swap(n, u, v):
    if (v-u) % n > n//2:
        u,v = v,u
    d = (v-u) % n
    word = []
    while d > 3:
        word.append(-((u+d-3) % n+1))
        d -= 3
    small = {1:(1,3,2,3,3), 2:(1,2,3,-1,-3), 3:(1,2,1,2,2)}
    return word+list(shifted(small[d],u,n))+undo(word)


def small_offset(sigma, b):
    n = len(sigma)
    if n <= 21:
        return lookup("P",sigma,b)
    # Each nontrivial cycle can be factored around any of its vertices.
    remaining = {i for i,v in enumerate(sigma) if i != v}
    word = []
    while remaining:
        first = min(remaining)
        cycle = [first]
        while sigma[cycle[-1]] != first:
            cycle.append(sigma[cycle[-1]])
        remaining.difference_update(cycle)
        anchor = min(range(len(cycle)), key=lambda j: sum(
            min((cycle[j]-v) % n,(v-cycle[j]) % n) for v in cycle))
        cycle = cycle[anchor:]+cycle[:anchor]
        for v in cycle[1:]:
            word.extend(swap(n,cycle[0],v))
    if b:
        word.extend(insert_left(0,n-1,n))
    return word


def at_nine(p):
    """Meet two exact physical radius-four balls at n=9."""
    def paths(root):
        words = {tuple(root):()}
        frontier = [tuple(root)]
        for _ in range(4):
            after = []
            for s in frontier:
                for i in range(1,10):
                    for m in (i,-i):
                        t = tuple(v%9 for v in apply_affine(s,[m]))
                        if t not in words:
                            words[t] = words[s]+(m,)
                            after.append(t)
            frontier = after
        return words
    left, right = paths(p), paths(range(9))
    middle = min(left.keys() & right.keys(), key=lambda s: (len(left[s])+len(right[s]),s))
    return list(left[middle])+undo(right[middle])


def four_mark_word(p, b=None):
    """Return signed one-based starts that sort p, for n=9 or n>=11."""
    p = tuple(p)
    n = len(p)
    if sorted(p) != list(range(n)) or (n != 9 and n < 11):
        raise ValueError("Expected a permutation of size 9 or at least 11.")
    if n == 9:
        return at_nine(p)
    if b is None:
        frequency = Counter((v-i) % n for i,v in enumerate(p))
        b = max(frequency,key=frequency.get)
    b %= n
    sigma = tuple((v-b) % n for v in p)
    marks = [i for i,v in enumerate(sigma) if i != v]
    if len(marks) > 4:
        raise ValueError("More than four sites differ from this rotation.")
    if 2*b > n:
        reflected = [(-p[-i % n]) % n for i in range(n)]
        return [-(1 if m>0 else -1)*((-abs(m)-2) % n+1)
                for m in four_mark_word(reflected,n-b)]
    if b <= 1:
        return small_offset(sigma,b)

    size = 11+(n-11) % 6
    c = min(range(b%3,size,3), key=lambda v:(abs(2*v-size),v))
    mode = "R" if b<c else "B"
    base_b = b if mode == "R" else c
    if marks:
        gaps = [(marks[(j+1) % len(marks)]-v-1) % n for j,v in enumerate(marks)]
        seed_gaps = [g%3 for g in gaps]
        spare = (size-len(marks)-sum(seed_gaps))//3
        for i,g in enumerate(gaps):
            retain = min(spare,g//3)
            seed_gaps[i] += 3*retain
            spare -= retain
        assert spare == 0
        sites = [0]
        for g in seed_gaps[:-1]:
            sites.append(sites[-1]+g+1)
        seed = list(range(size))
        for i,j in enumerate(marks):
            seed[sites[i]] = sites[marks.index(sigma[j])]
        multiplicities = [(g-g0)//3 for g,g0 in zip(gaps,seed_gaps)]
    else:
        seed = list(range(size))
        multiplicities = [(n-size)//3]

    base_word = lookup(mode,seed,base_b)
    x = [(v+base_b) % size for v in seed]
    overrun = (size+3-2*b)//4 if mode == "R" else 0
    choices = supported_gaps(x,base_b,base_word,overrun)
    left = (b-base_b)//3
    packets = []
    for count,(rc,lc) in zip(multiplicities,choices):
        take = min(left,count)
        if take:
            packets.extend([(lc[0],-1)]*take)
        if count>take:
            packets.extend([(rc[0],1)]*(count-take))
        left -= take
    assert left == 0
    word = inflate_word(size,base_b,base_word,packets)
    generated = inflated_permutation(x,base_b,packets)
    delta = next(d for d in range(n) if translate(generated,d) == p)
    return list(shifted(word,delta,n))


def verify():
    rng = random.Random(6648)
    total = 0
    for _ in range(230):
        n = rng.randrange(11,75)
        b = rng.randrange(n)
        sites = rng.sample(range(n),rng.choice((0,2,3,4)))
        target = sites[:]
        rng.shuffle(target)
        s = list(range(n))
        for i,v in zip(sites,target):
            s[i] = v
        p = [(v+b) % n for v in s]
        word = four_mark_word(p)
        assert len(word) <= (n*n//4+4)//3
        assert [v%n for v in apply_affine(p,word)] == list(range(n))
        total += len(word)
    print(f"230 constructed four-mark words verified, {total:,} physical moves.")


if __name__ == "__main__":
    verify()
