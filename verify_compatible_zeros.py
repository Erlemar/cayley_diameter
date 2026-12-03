"""Sharp cap on every minimum three-divisible code with at least M zero rows."""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import isqrt
from random import Random

from wrapped4_bridge import (apply_affine, bridges, clipped_word, growth,
                             source_from_code)
from wrapped4_perfect_binary import perfect_bridge, uniform_word


def cases():
    possible = set()
    for r in range(1,4):
        for z in range(3,23,3):
            for m in range(r,2*r-r*(r-1)//2+1):
                last = z
                for _ in range(r):
                    last += (last+10)//11
                if last-z>m:
                    continue
                for differences in combinations_with_replacement(range(3,z,3),m):
                    q = sum(differences)
                    if r>len(set(differences)) or q>6*r:
                        continue
                    for n in range(20,2*z+isqrt(4*(6*r+1-q)+3)+1):
                        if n>z+m and z*(n-z)-q+6*(r+1)>3*((n*n//4+4)//3):
                            possible.add((n,z,differences))
    return sorted(possible)


@cache
def has_bridge(gaps):
    return any(growth(seed,gaps) is not None for seed in bridges())


@cache
def segments(zeros, highs):
    """All linear binary strings with no viable bridge entirely in the string."""
    if min(zeros,highs)<0:
        return ()
    if zeros==highs==0:
        return ((),)
    result = []
    for bit,previous in ((0,segments(zeros-1,highs)),(1,segments(zeros,highs-1))):
        for prefix in previous:
            row = prefix+(bit,)
            sites = [i for i,c in enumerate(row) if c==0]
            if len(sites)>=3:
                x,a,b,y = ([-1]+sites)[-4:]
                if has_bridge((a-x-1,b-a-1,y-b-1,len(row)-1-y)):
                    continue
            result.append(row)
    return tuple(result)


def arrangements(n,z,differences):
    def place(i,zeros,highs):
        if i+1==len(differences):
            for seg in segments(zeros,highs):
                yield (differences[i],)+seg
            return
        for a in range(zeros+1):
            for b in range(highs+1):
                heads = segments(a,b)
                if not heads:
                    continue
                for tail in place(i+1,zeros-a,highs-b):
                    for seg in heads:
                        yield (differences[i],)+seg+tail
    # For each of the 29 cases the circular order of the differences is unique.
    assert len(differences)<=2 or len(set(differences))<=2 and len(differences)==3
    for v in place(0,z,n-z-len(differences)):
        yield tuple(0 if x==0 else z if x==1 else z-x for x in v)


@cache
def binary_extra(bits,height):
    n = len(bits)
    zeros = [i for i,active in enumerate(bits) if not active]
    z = len(zeros)
    gaps = [(p-zeros[j-1]-1)%n for j,p in enumerate(zeros)]
    if any(gaps[i]%3==gaps[i-1]%3==0 for i in range(z)):
        return 0
    if max(gaps)>=3 and all(sum(gaps[(i-j)%z] for j in range(height))%3==0 for i in range(z)):
        return 0
    return 2


@cache
def best(code):
    levels = sorted(set(code)-{0})
    if not levels:
        return 0, None
    n = len(code)
    zeros = [i for i,c in enumerate(code) if not c]
    z = len(zeros)
    gaps = [(p-zeros[j-1]-1)%n for j,p in enumerate(zeros)]
    first = levels[0]
    options = {first:(binary_extra(tuple(x>0 for x in code),first),None,0,None)}
    for j,site in enumerate(zeros):
        local = tuple(gaps[(j+i)%z] for i in range(4))
        a,b = local[1:3]
        usable = [(seed,extra) for seed in bridges() if (extra:=growth(seed,local)) is not None]
        if a%3==b%3==0:
            usable.append((perfect_bridge(a,b),(0,0)))
        for seed,extra in usable:
            anchor = site-seed.gaps[0]
            width = seed.width+sum(extra)
            entries = [code[(anchor+i)%n] for i in range(width)]
            supported = min((c for c in entries if c),default=levels[-1])
            charge = len(seed.moves)-seed.width+3
            for height in levels:
                if height<=supported and (height not in options or charge<options[height][0]):
                    options[height] = charge,seed,anchor,extra
    def score(h):
        return options[h][0]+best(tuple(max(0,c-h) for c in code))[0]
    height = min(options,key=score)
    return score(height),(height,*options[height][1:])


def word(code):
    initial = code
    n = len(code)
    path = []
    while any(code):
        height,seed,anchor,deltas = best(code)[1]
        if seed is None:
            path += uniform_word(tuple(x>0 for x in code),height)
        else:
            path += clipped_word(code,height,anchor,seed,deltas)
        code = tuple(max(0,code[(i-height)%n]-height) for i in range(n))
    assert len(path)==sum(initial)//3+best(initial)[0]
    return path


def verify():
    census = Counter()
    sampled = 0
    all_cases = cases()
    assert len(all_cases)==29
    rng = Random(704198)
    for n,z,differences in all_cases:
        count = 0
        for code in arrangements(n,z,differences):
            distance = sum(code)//3+best(code)[0]
            assert distance<=(n*n//4+4)//3
            if count==0 or rng.randrange(1300)==0:
                w = word(code)
                assert apply_affine(source_from_code(code),w)==list(range(n))
                sampled += 1
            count += 1
        census[n] += count
        best.cache_clear()
        binary_extra.cache_clear()
    assert +census==Counter({20:69544,21:2000,22:3944,24:2,25:6,26:27})
    print(f'Verified {len(all_cases)} parameter cases, {sum(census.values())} residual codes, '
          f'and {sampled} independently decoded sorting words.')


if __name__=='__main__':
    verify()
