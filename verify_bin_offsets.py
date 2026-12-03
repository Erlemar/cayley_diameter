"""Independently replay the extra small words and test all whole-bin offset branches."""

from itertools import product
import random

from verify_triple_tiles import turn
from wrapped4_bin_offsets import extra_words, rooted, short, sorting_word
from wrapped4_intervals import physical_word
from wrapped4_triple_tiles import centers, labels, parity


def replay(shape, t, word):
    n = 3*len(shape)
    state = [(i+3*t)%n for i in labels(shape)]
    for v in word:
        turn(state,v,cyclic=True)
    assert state == list(range(n))


def verify():
    word_count = 0
    for (shape,t),(sg,b,a,c) in extra_words().items():
        assert labels(shape) == sg and 3*t == b
        s = list(sg)
        for v in a:
            turn(s,v)
        s = s[b:]+s[:b]
        for v in c:
            turn(s,v)
        assert s == list(range(len(sg)))
        word_count += 1
    for k in (2,3,4):
        for t in product(range(6),repeat=k):
            p = parity(t)
            if k < 4:
                for b in centers(k):
                    z = short(t,b)
                    assert len(z[2])+len(z[3]) <= 3*b*(k-b)+2-p
                b,charge = 0, (6 if k == 2 else 8)-p
            else:
                b,charge = 1, 4-p
            z = short(t,b)
            assert len(z[2])+len(z[3]) <= 3*b*(k-b)+charge
    rng = random.Random(16811036)
    paths = moves = 0
    for m in range(4,37):
        shapes = [tuple(rng.randrange(6) for _ in range(m)),
                  tuple(rng.choice((1,2,5)) for _ in range(m)),
                  tuple(rng.choice((0,3,4) if i%4 == 0 else (1,2,5)) for i in range(m)),
                  tuple(rng.choice((0,3,4) if i%2 == 0 else (1,2,5)) for i in range(m))]
        for shape in shapes:
            for b in centers(m):
                tile = rooted(shape,b)
                assert len(tile[2])+len(tile[3]) <= 3*b*(m-b)+2-parity(shape)
                replay(shape,b,physical_word(tile))
            for b in range(m):
                word = sorting_word(shape,b)
                assert len(word) <= ((3*m)**2//4+4)//3
                replay(shape,b,word)
                moves += len(word)
                paths += 1
    print(f"{word_count:,} extra literals. All small charge inequalities verified. "
          f"{paths:,} all-offset paths replayed with {moves:,} moves.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
