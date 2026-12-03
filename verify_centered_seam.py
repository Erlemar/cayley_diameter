"""Rebuild the even-width centered induction and check literal fixed-seam words."""
from collections import Counter
from itertools import product
from random import Random

from wrapped4_centered_seam import literal_pairs, sharp_even, surround
from wrapped4_intervals import check, concatenate
from wrapped4_triple_tiles import labels, parity, small


def verify():
    fallback = 0
    for flags in product(range(2),repeat=10):
        if sum(flags)%2:
            continue
        if all(sum(flags[:i])%2 for i in (4,5,6)):
            assert flags[4:6] == (0,0) and sum(flags[:4])%2 and sum(flags[-4:])%2
            fallback += 1
    assert fallback == 64
    for p in product((0,3,4),repeat=2):
        tile = small(p,1)
        check(tile)
        assert len(tile[2])+len(tile[3]) == 3
    assert len(literal_pairs()) == 14
    rng, counts = Random(775),Counter()

    def test(tile,shape,e):
        n = len(shape)
        assert tuple(tile[0]) == labels(shape) and tile[1] == 3*e
        check(tile)
        cost = len(tile[2])+len(tile[3])
        assert cost == 3*e*(n-e)+parity(shape)
        counts['boards'] += 1
        counts['turns'] += cost

    # One archive word and one nested shell. Each must admit arbitrary insertions.
    for side in ((1,2,0,1),(0,0,0,1)):
        for gap in ((),(0,4),(3,4,0,3),(3,4,0,3,4)):
            centers = {len(gap)//2,(len(gap)+1)//2}
            for e in centers:
                inner = small(gap,e) if gap else None
                test(surround(side,inner,side),side+gap+side,4+e)
    for k in range(4,57,2):
        for _ in range(9):
            shape = tuple(rng.randrange(6) for _ in range(k))
            test(sharp_even(shape),shape,k//2)
        # An ordered end at odd width supports either quota at the fixed seam.
        for e in (0,1):
            tile = concatenate((sharp_even(shape),(labels((0,)),3*e,(),())))
            test(tile,shape+(0,),k//2+e)
    print('Ten-bin even sign classes 512, odd-end configurations 64. Literal and nested shells verified.')
    print('Fixed-seam labeled replays',dict(counts),flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
