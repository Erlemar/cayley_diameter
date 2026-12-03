"""Sort any minimum affine lift by clipping at the bands of nondivisible heights.

Moves use signed one-based starts. Positive moves rotate to the left. Every
factor is sorted as an affine permutation so the words can be concatenated.
"""

from collections import Counter
from random import Random

from wrapped4_bridge import (
    apply_affine, compatible_word, expand_bridge, growth, inverse_at, source_from_code,
)
from wrapped4_contracted_rectangles import contracted_route, physical_word
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_one_residue import above, local_correction, paid_before_last, templates
from wrapped4_three_zeros import stable_side, turn_at


def exterior(code, anchor, width):
    n = len(code)
    moves = []
    for offset in range(n-1, width-1, -1):
        start = anchor+offset
        height = code[start % n]
        if height == 3:
            moves.append(turn_at(start, 1, n))
        elif height:
            moves.extend(local_correction(start, height, n))
    return moves


def mixed_word(code):
    """Sort one band of heights zero through three with at least one short row."""
    n = len(code)
    low = [i for i,h in enumerate(code) if h < 3]
    if n < 12 or min(code) < 0 or max(code) > 3 or all(code[i] == 0 for i in low):
        raise ValueError("Expected a mixed band on at least twelve sites")
    if len(low) < 3:
        raise ValueError("Too few low rows for a minimum lift of height three")
    gaps = [(low[(i+1) % len(low)]-site-1) % n for i,site in enumerate(low)]
    stable = None
    for i,site in enumerate(low):
        if any(code[low[(i+j) % len(low)]] for j in range(3)):
            continue
        layout = tuple(gaps[(i+j) % len(low)] for j in (-1,0,1,2))
        stable = site,layout[1],layout[2]
        for seed in templates():
            deltas = growth(seed,layout)
            if deltas is None:
                continue
            anchor = site-seed.gaps[0]
            width = seed.width+sum(deltas)
            if width > n:
                continue
            left,right = expand_bridge(seed,deltas)
            word = list(inverse_at(left,anchor,n))
            word.extend(exterior(code,anchor,width))
            word.extend(inverse_at(right,anchor+3,n))
            return word,"bridge"
    if stable:
        anchor,a,b = stable
        left,right = stable_side((a,b),True),stable_side((a,b),False)
        assert len(left)+len(right) <= a+b+8
        word = [turn_at(anchor+j,sign,n) for j,sign in left]
        word.extend(exterior(code,anchor,a+b+3))
        word.extend(turn_at(anchor+3+j,-sign,n) for j,sign in reversed(right))
        return word,"padded"
    route,core = contracted_route(source_from_code(code))
    assert core <= 3*len(low)
    return physical_word(n,route),"contracted"


def residue_word(code):
    """Return a sorting word and the measured excess at each mixed band."""
    n = len(code)
    if n < 12 or min(code) < 0 or 0 not in code:
        raise ValueError("Expected an affine code on a circle of at least twelve sites")
    bands = sorted({c//3 for c in code if c % 3})
    consumed = 0
    current = list(code)
    moves,trace = [],[]

    def clip(height, mixed):
        nonlocal consumed,current
        if height <= 0:
            return
        part = [min(v,height) for v in current]
        if mixed:
            word,method = mixed_word(part)
            trace.append((method,part.count(0),part.count(1),part.count(2),3*len(word)-sum(part)))
        else:
            word,_ = compatible_word(part,templates())
        moves.extend(word)
        current = above(current,height)
        consumed += height

    for band in bands:
        clip(3*band-consumed,False)
        clip(3,True)
    clip(max(current),False)
    return moves,trace


def allowance(n,z,k1,k2,bands):
    k = k1+k2
    u = paid_before_last(n,max(z,3))
    if z > 5*k and z >= 6:
        return 14*k1+10*k2+6*(2*bands+1+u)
    return 126*k+6*(bands+1+u)


def clipped_mixed_word(code, height, anchor, seed, deltas):
    """Clear a whole clipped factor using a bridge with full interior heights."""
    n = len(code)
    width = seed.width+sum(deltas)
    left,right = expand_bridge(seed,deltas)
    word = list(inverse_at(left,anchor,n))
    outside = [(j,code[(anchor+j) % n]) for j in range(n-1,width-1,-1)]
    for level in range(0,height,3):
        for j,original in outside:
            take = min(3,max(0,original-level))
            if take == 3:
                word.append(turn_at(anchor+j,1,n))
            elif take:
                word.extend(local_correction(anchor+j,take,n))
        if level+3 < height:
            word.extend(turn_at(anchor+j,1,n) for j in range(width-1,2,-1))
            anchor += 3
    word.extend(inverse_at(right,anchor+3,n))
    return word


def zero_rich_word(code):
    """Clip directly through all residue bands when zeros outnumber five per bad row."""
    n = len(code)
    current = list(code)
    bad = sum(v % 3 != 0 for v in current)
    if n < 12 or current.count(0) <= 5*bad or current.count(0) < 3:
        raise ValueError("Need three zeros and more than five zeros per exceptional row")
    word,stages = [],[]
    while any(current):
        zero = [i for i,value in enumerate(current) if value == 0]
        gaps = [(zero[(i+1) % len(zero)]-site-1) % n for i,site in enumerate(zero)]
        ceiling = 3*((max(current)+2)//3)
        best = None
        for i,site in enumerate(zero):
            layout = tuple(gaps[(i+j) % len(zero)] for j in (-1,0,1,2))
            for seed in templates():
                deltas = growth(seed,layout)
                if deltas is None:
                    continue
                anchor = site-seed.gaps[0]
                width = seed.width+sum(deltas)
                inside = [current[(anchor+j) % n] for j in range(width)]
                if any(v % 3 for v in inside):
                    continue
                height = min((v for v in inside if v),default=ceiling)
                extra = len(seed.moves)-seed.width+3
                if best is None or (height,-extra) > best[0]:
                    best = (height,-extra),anchor,seed,deltas
        assert best is not None
        (height,neg_extra),anchor,seed,deltas = best
        part = clipped_mixed_word(current,height,anchor,seed,deltas)
        short = sum((0,14,10)[v % 3] for v in current if v < height)
        assert 3*len(part) == sum(min(height,v) for v in current)-3*neg_extra+short
        word.extend(part)
        next_code = above(current,height)
        stages.append((len(zero),next_code.count(0),-neg_extra))
        if any(next_code):
            old_bad = sum(v % 3 != 0 for v in current)
            assert 5*(next_code.count(0)-len(zero)+old_bad) >= len(zero)
        current = next_code
    return word,stages


def zero_rich_paid(n,z,bad):
    """Bound the number of paid stages using integer gains, including the last."""
    count = 0
    while 3*z <= 2*n:
        count += 1
        z += max(1,(z+4)//5-bad)
    return count


def verify():
    rng = Random(930362)
    modes = Counter()
    totals = [0,0,0,0]

    def check(code):
        n = len(code)
        lift = source_from_code(code)
        assert outgoing_counts(lift) == code
        word,trace = residue_word(code)
        assert apply_affine(lift,word) == list(range(n))
        bad = Counter(v % 3 for v in code)
        bands = len({v//3 for v in code if v % 3})
        assert 3*len(word)-sum(code) <= allowance(n,code.count(0),bad[1],bad[2],bands)
        for method,z,k1,k2,cost in trace:
            modes[method] += 1
            assert cost <= 126*(k1+k2)
            if z > 2*(k1+k2):
                assert cost <= 24+14*k1+10*k2
            if z > 5*(k1+k2):
                assert cost <= 6+14*k1+10*k2
        z = code.count(0)
        if z >= 3 and z > 5*(bad[1]+bad[2]):
            direct,stages = zero_rich_word(code)
            assert apply_affine(lift,direct) == list(range(n))
            assert sum(price != 0 for _,_,price in stages) <= zero_rich_paid(n,z,bad[1]+bad[2])
            totals[2] += 1
            totals[3] += len(direct)
        totals[0] += 1
        totals[1] += len(word)

    for n in range(12,55):
        for _ in range(15):
            p = list(range(n))
            rng.shuffle(p)
            check(outgoing_counts(minimum_lift(p)))
        # Many zeros and few residuals exercise the cheaper seeds in large gaps.
        for _ in range(6):
            code = [0]*n
            for i in rng.sample(range(n),n//4):
                code[i] = rng.randint(1,4)
            check(code)
    for a in range(10):
        for b in range(10):
            # Consecutive true zeros in low rank order, with unfavorable gaps.
            check([0]+[3]*a+[0]+[3]*b+[0]+[1,2,1]*4)
    for n in range(16,91):
        for _ in range(5):
            code = [3*rng.randrange(1,10) for _ in range(n)]
            zeros = rng.sample(range(n),rng.randrange(max(7,n//3),2*n//3+1))
            for i in zeros:
                code[i] = 0
            for i in rng.sample([i for i,h in enumerate(code) if h],max(1,(len(zeros)-1)//6)):
                code[i] -= rng.choice((1,2))
            check(code)
    print(totals[0],"affine sorts,",totals[1],"turns; mixed bands",dict(modes))
    print(totals[2],"direct clipped sorts,",totals[3],"turns")


if __name__ == "__main__":
    verify()
