"""Two exact physical distances for a half-turn after swapping neighboring pairs."""
from wrapped4_bridge import apply_affine
from verify_matching_starts import check_starts

WORDS = {
    18: (8,6,4,2,1,18,-3,16,14,12,11,-7,-4,1,10,-13,-15,18,8,6,-4,-1,17,-5,-7,-9),
    24: (-4,1,-6,-8,-10,7,-12,-13,-14,11,10,-16,-18,-20,-22,-23,-24,-3,-4,-6,9,
         21,19,17,15,-12,-13,-24,-1,22,20,18,16,15,14,-3,-6,9,12,8,11,-5,8,6,4,2),
}


def verify():
    for n, word in WORDS.items():
        h = n//2
        mate = tuple(i ^ 1 for i in range(n))
        assert not check_starts(mate, True)
        physical = [(j+h) % n for j in mate]
        end = apply_affine(physical, word)
        assert all(v % n == i for i, v in enumerate(end))
        assert len(word) == h*(h-1)//3+2
        print(n, 'sites, distance', len(word))


if __name__ == '__main__':
    verify()
