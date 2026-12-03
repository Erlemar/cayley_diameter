"""Compose interval charts by stable shuffles of their residual bands.

Also lift a given two-part chart by replacing any individual source symbols
by ordered intervals of length one modulo three.
"""
from collections import Counter
from random import Random

from wrapped4_binary_excess import binary_bound, binary_word
from wrapped4_blocks import exchange
from wrapped4_bridge import rotate_linear
from wrapped4_general import shifted, undo
from wrapped4_intervals import check
from wrapped4_shuffles import emit_sweep


def residue_shuffle(bits):
    """Erase monochromatic triples before sorting the remaining bit string."""
    moves = []
    start = 0
    while True:
        zero, one = bits.find("000"), bits.find("111")
        if zero < 0 and one < 0:
            break
        remove_zeros = zero >= 0 and (one < 0 or zero < one)
        at = zero if remove_zeros else one
        start, bits = emit_sweep(moves,start,bits,at,remove_zeros)
    moves += binary_word(bits,start)
    return moves


def route_intervals(tiles):
    n = sum(len(t[0]) for t in tiles)
    if n < 12:
        raise ValueError("The residual binary words use a host of at least twelve sites")
    sigma, before, after = [], [], []
    left_bits, right_bits = [], []
    u = v = e = charge = 0
    for order, cut, front, back in tiles:
        at = len(sigma)
        sigma.extend(at+x for x in order)
        before.extend(shifted(front,at,n))
        after.extend(shifted(back,at,n))
        rest = len(order)-cut
        left_bits.append("0"*cut+"1"*rest)
        right_bits.append("0"*rest+"1"*cut)
        e += cut
        u += cut%3
        v += rest%3
        charge += 3*(len(front)+len(back))-cut*rest
    front = before+residue_shuffle("".join(left_bits))
    back = undo(residue_shuffle("".join(right_bits)))+after
    tile = tuple(sigma),e,front,back
    assert 3*(len(front)+len(back))-e*(n-e) <= charge+2*binary_bound(u,v)
    check(tile)
    return tile


def inflate_chart(tile, triples):
    """Return the inflated chart, front set, site travel and pair crossings."""
    sigma, e, front, back = tile
    n = len(sigma)
    if len(triples) != n or any(t < 0 for t in triples):
        raise ValueError("Supply a nonnegative triple multiplicity for each source site")
    sizes = [1+3*t for t in triples]
    total = sum(sizes)
    slots = list(range(n))
    travel = [0]*n
    pairs = Counter()

    def lift(word):
        result = []
        for move in word:
            j = abs(move)-1
            four = slots[j:j+4]
            pivot = four[0] if move>0 else four[-1]
            passive = four[1:] if move>0 else four[:-1]
            start = sum(sizes[i] for i in slots[:j])
            a, b = sizes[pivot],sum(sizes[i] for i in passive)
            if move<0:
                a,b = b,a
            result.extend(exchange(start,a,b,total))
            travel[pivot] += 3
            for i in passive:
                travel[i] += 1
                pairs[tuple(sorted((pivot,i)))] += 1
            rotate_linear(slots,move)
        return result

    new_front = lift(front)
    left = set(slots[:e])
    new_cut = sum(sizes[i] for i in left)
    slots[:] = slots[e:]+slots[:e]
    new_back = lift(back)
    assert [sigma[i] for i in slots] == list(range(n))
    starts = [0]*n
    pos = 0
    for i in slots:
        starts[i] = pos
        pos += sizes[i]
    inflated = tuple(j for i in range(n) for j in range(starts[i],starts[i]+sizes[i]))
    result = inflated,new_cut,new_front,new_back
    original_length = len(front)+len(back)
    extra = sum(a*b for a,b in zip(triples,travel))
    extra += 3*sum(t*triples[i]*triples[j] for (i,j),t in pairs.items())
    assert len(new_front)+len(new_back) == original_length+extra
    check(result)
    return result,left,travel,pairs


def rectangle_tile(a,b):
    """The relative order R_{-a} needs no local turns at its natural offset."""
    s=a+b
    return tuple((i-a)%s for i in range(s)),a,(),()


def sample_tile(rng,n):
    cut=rng.randrange(n+1)
    slots=list(range(n))
    front=[rng.choice((-1,1))*rng.randrange(1,n-2) for _ in range(rng.randrange(7))]
    back=[rng.choice((-1,1))*rng.randrange(1,n-2) for _ in range(rng.randrange(7))]
    for mv in front:
        rotate_linear(slots,mv)
    slots=slots[cut:]+slots[:cut]
    for mv in back:
        rotate_linear(slots,mv)
    inverse=[0]*n
    for target,source in enumerate(slots):
        inverse[source]=target
    return tuple(inverse),cut,front,back


def main():
    rng=Random(199522)
    joins=grows=turns=perfect=0
    for j in range(220):
        if j%3==0:
            rects=[(3*rng.randrange(1,4),rng.randrange(1,10)) for _ in range(rng.randrange(3,13))]
            tiles=[rectangle_tile(a,b) for a,b in rects]
        else:
            tiles=[sample_tile(rng,rng.randrange(4,13)) for _ in range(rng.randrange(3,11))]
        combined=route_intervals(tiles)
        length=len(combined[2])+len(combined[3])
        if j%3==0:
            q=sum(a for a,b in rects)
            p=sum(b for a,b in rects)
            assert 3*length==p*q-sum(a*b for a,b in rects)
            perfect+=1
        joins+=1
        turns+=length
        base=rng.choice(tiles)
        multiplicity = [rng.randrange(3) for _ in base[0]]
        result,left,travel,pairs = inflate_chart(base,multiplicity)
        old_width,old_cut = len(base[0]),base[1]
        linear = sum(multiplicity[i]*(travel[i]-(old_width-old_cut if i in left else old_cut))
                     for i in range(old_width))
        bilinear = sum(multiplicity[i]*multiplicity[j]*
                       (pairs[i,j]-int((i in left) != (j in left)))
                       for j in range(old_width) for i in range(j))
        def charge(t):
            return 3*(len(t[2])+len(t[3]))-t[1]*(len(t[0])-t[1])
        assert charge(result)-charge(base) == 3*linear+9*bilinear
        grows+=1
        turns+=len(result[2])+len(result[3])
    print(f"Replayed {joins} interval compositions and {grows} weighted inflations, totaling {turns} turns.")
    print(f"Verified the exact distance formula in {perfect} variable-width families.")


if __name__ == "__main__":
    main()
