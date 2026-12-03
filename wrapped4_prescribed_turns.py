"""Construct short rotation words beginning with prescribed disjoint four-turns.

Positive letters rotate a window left. Starts in public words are signed and
one-based. All stable shuffles below keep the order of individual equal-color
labels. A zero is a member of the band being gathered at the front.
"""
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from random import Random

from wrapped4_general import shifted, undo
from wrapped4_rotation_words import parity_bound, rotation_distance, rotation_word
from wrapped4_runs import rectangle
from wrapped4_single_site import turn


@lru_cache(None)
def short_shuffle(colors):
    if colors == tuple(sorted(colors)):
        return ()
    for i in range(len(colors) - 3):
        band = colors[i:i+4]
        if band in ((1,0,0,0), (1,1,1,0)):
            after = colors[:i] + tuple(sorted(band)) + colors[i+4:]
            tail = short_shuffle(after)
            if tail is not None:
                letter = i+1 if band[1] == 0 else -(i+1)
                return (letter,) + tail
    return None


def add_triple(source, word, at, color):
    """Insert a monochrome triple into an exact stable linear sorting word."""
    cut = at
    goal = (source[:at].count(0) if color == 0 else
            source.count(0) + source[:at].count(1))
    result = []
    for letter in word:
        start = abs(letter)-1
        if start < cut < start+4:
            block = (1,0,0,0) if letter > 0 else (1,1,1,0)
            i = cut-start
            seven = block[:i] + (color,)*3 + block[i:]
            local = short_shuffle(seven)
            assert local is not None
            result.extend((start+abs(v))*(1 if v>0 else -1) for v in local)
            cut = start + (block[:i].count(0) if color == 0 else
                           block.count(0)+block[:i].count(1))
        else:
            widened = start+1+3*(cut<=start)
            result.append(widened if letter>0 else -widened)
    if color == 0:
        assert goal <= cut
        result.extend(range(cut,goal,-1))
    else:
        assert goal >= cut
        result.extend(-j for j in range(cut+1,goal+1))
    return result


def complete_pivots(core, positive, negative):
    """Color two free positions for each pivot, recording the triple deletions."""
    removed = []
    core = list(core)
    while any(v is not None for v in core):
        for i in range(len(core)-2):
            three = core[i:i+3]
            if three.count(None) == 2:
                color = next(v for v in three if v is not None)
                removed.append((i,color))
                del core[i:i+3]
                break
        else:
            raise AssertionError("Two available sites per remaining pivot suffice.")
    assert len(core) == positive+negative
    base = [1]*positive + [0]*negative
    return base, removed


def exact_gather(base, removals, reverse_colors=False):
    colors = [v ^ reverse_colors for v in base]
    if colors == sorted(colors):
        word = []
    else:
        word = rectangle(colors.count(1),colors.count(0),0)
        assert 3*len(word) == colors.count(1)*colors.count(0)
    for at, raw in reversed(removals):
        c = raw ^ reverse_colors
        word = add_triple(colors,word,at,c)
        colors[at:at] = [c]*3
    return colors, word


def reflect(letter, n):
    at = abs(letter)-1
    return (-1 if letter>0 else 1)*(1+(-at-3) % n)


def prescribed(n, b, letters):
    """Return a physical word for R_b beginning with the given disjoint turns.

    Both rotation band sizes must be at least three times the number of turns.
    If both widths are 1 modulo 3, some layouts pay two extra moves. The
    returned integer is the extra cost of this construction.
    """
    letters = tuple(letters)
    k, a = len(letters), n-b
    if k == 0 or min(a,b)<3*k or any(not 1<=abs(v)<=n for v in letters):
        raise ValueError("Need disjoint turns and at least three sites per turn in each band.")
    occupied = {(abs(v)-1+i) % n for v in letters for i in range(4)}
    if len(occupied) != 4*k:
        raise ValueError("Prescribed windows overlap.")

    def options(width):
        if width % 3 == 0:
            return 0,0
        if width % 3 == 2:
            return 0,2
        if width-3*k >= 4 and any(all((s+j) % n not in occupied for j in range(4))
                                     for s in range(n)):
            return 0,4
        return 2,1

    if options(a) < options(b):
        word, extra = prescribed(n,a,[reflect(v,n) for v in letters])
        return [reflect(v,n) for v in word], extra
    extra, h = options(b)
    gap = abs(letters[0])-1
    if h:
        gap = next(s for s in range(n) if all((s+j) % n not in occupied for j in range(h)))
    origin = (gap+h) % n
    gadgets = sorted((((abs(v)-1-origin) % n, 1 if v>0 else -1) for v in letters),
                     reverse=True)
    core = [None]*(n-h)
    before, after = [], []
    for start, sign in gadgets:
        assert start+4 <= len(core)
        c = int(sign<0)
        before.append((start+int(sign>0),c))
        after.append((start+int(sign<0),c))
        core[start:start+4] = [1-c]
    base, inner = complete_pivots(core,a-3*k,b-3*k-h)
    current, gather = exact_gather(base,after+inner)
    original_flipped, back = exact_gather(base,before+inner,True)
    original = [1-v for v in original_flipped]
    for start, sign in gadgets:
        turn(original,start,4,sign)
    assert original == current

    word = list(letters) + list(shifted(gather,origin,n))
    if h:
        word.extend(shifted(rectangle(a,h,0),origin+b-h,n))
    word.extend(shifted(undo(back),origin-a,n))
    assert len(word) == parity_bound(a*b)+extra
    return word, extra


def exceptional_word(letters):
    """Transform one of four twenty-site words to the requested five windows."""
    p = [(i+10) % 20 for i in range(20)]
    for v in letters:
        turn(p,abs(v)-1,4,1 if v>0 else -1)
    path = Path(__file__).with_name("five_turn_twenty_words.txt")
    for line in path.read_text().splitlines():
        signs,*moves = line.split()
        assert len(signs)==5
        start = [(1+4*j)*(1 if c=="+" else -1) for j,c in enumerate(signs)]
        witness = list(map(int,moves))
        for mirror in (False,True):
            for d in range(20):
                def transform(word):
                    w = [reflect(v,20) if mirror else v for v in word]
                    return list(shifted(w,d,20))
                if set(transform(start))==set(letters):
                    result = transform(witness)
                    assert len(result)<=33
                    for v in result:
                        turn(p,abs(v)-1,4,1 if v>0 else -1)
                    assert p==list(range(20))
                    return result
    raise AssertionError("Uncovered orbit of five disjoint turns.")


def perturbed_word(n, b, letters):
    """Sort a rotation after arbitrary disjoint turns for every n >= 20."""
    if n<20 or not 0<=b<n:
        raise ValueError("This all-offset constructor uses n >= 20.")
    k = len(letters)
    if any(not 1<=abs(v)<=n for v in letters) or len({
            (abs(v)-1+i) % n for v in letters for i in range(4)}) != 4*k:
        raise ValueError("Expected disjoint signed four-turns.")
    cap = (n*n//4+4)//3
    j = min(k,b//3,(n-b)//3)
    if rotation_distance(n,b)+k <= cap:
        return undo(letters)+rotation_word(n,b)
    if j:
        word, _ = prescribed(n,b,letters[:j])
        result = undo(letters[j:])+word[j:]
        if len(result)<=cap:
            return result
    assert (n,b,k)==(20,10,5)
    return exceptional_word(letters)


def budget_check():
    """Verify the finite parameters left by the n >= 44 inequality."""
    failures = []
    for n in range(20,44):
        for m in range(n//2+1):
            a = n-m
            for k in range(1,n//4+1):
                j = min(k,m//3)
                cost = rotation_distance(n,m)+k
                if j:
                    four_gap = (j<k or n-4*k>3*k)
                    extra = 2*int(a%3==m%3==1 and not (a-3*j>=4 and four_gap))
                    cost = min(cost,parity_bound(a*m)+k-2*j+extra)
                if cost>(n*n//4+4)//3:
                    failures.append((n,m,k))
    assert failures==[(20,10,5)]


def check(n, b, letters):
    word, extra = prescribed(n,b,letters)
    assert word[:len(letters)] == list(letters)
    p = [(i+b) % n for i in range(n)]
    for v in word:
        assert 1<=abs(v)<=n
        turn(p,abs(v)-1,4,1 if v>0 else -1)
    assert p == list(range(n))
    return extra


def verify():
    cases, surplus = 0,0
    budget_check()
    for n in range(7,19):
        for k in range(1, min(2,n//6)+1):
            for tail in combinations(range(4,n-3),k-1):
                starts = (0,)+tail
                for signs in product((-1,1),repeat=k):
                    letters = [(i+1)*v for i,v in zip(starts,signs)]
                    for b in range(3*k,n-3*k+1):
                        surplus += check(n,b,letters)>0
                        cases += 1
    rng = Random(871203)
    for _ in range(750):
        k = rng.randint(1,9)
        a,b = (3*k+rng.randrange(13) for _ in range(2))
        n = a+b
        gaps = [0]*k
        for _ in range(n-4*k):
            gaps[rng.randrange(k)] += 1
        at = rng.randrange(n)
        letters = []
        for g in gaps:
            letters.append(rng.choice((-1,1))*(1+at % n))
            at += 4+g
        rng.shuffle(letters)
        surplus += check(n,b,letters)>0
        cases += 1
    print("Prescribed prefixes and full physical endpoints checked",cases,
          "two-extra constructions",surplus)
    for signs in product((-1,1),repeat=5):
        for shift in range(4):
            exceptional_word([(1+shift+4*j)*s for j,s in enumerate(signs)])
    for _ in range(900):
        n = rng.randint(20,83)
        k = rng.randint(0,n//4)
        b = rng.randrange(n)
        starts = sorted(rng.sample(range(n-3*k),k))
        origin = rng.randrange(n)
        letters = [rng.choice((-1,1))*(1+(origin+s+3*i) % n) for i,s in enumerate(starts)]
        p = [(i+b) % n for i in range(n)]
        for v in letters:
            turn(p,abs(v)-1,4,1 if v>0 else -1)
        w = perturbed_word(n,b,letters)
        for v in w:
            turn(p,abs(v)-1,4,1 if v>0 else -1)
        assert len(w)<=(n*n//4+4)//3 and p==list(range(n))
    print("Replayed every five-turn exception and 900 unrestricted-offset words.")


if __name__ == "__main__":
    verify()
