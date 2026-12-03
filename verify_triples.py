"""Check exact distances for all 6^6 antipodal triple arrangements on 18 sites."""

from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
import gzip

from wrapped4_bridge import apply_affine


UNITS = tuple(permutations(range(3)))
IDENTITY = (0,1,2)


@lru_cache(None)
def orientation(u):
    return (tuple(u.index(i) for i in range(3)),
            tuple(2-u[2-i] for i in range(3)))


def orbit(shape):
    inverse = tuple(orientation(u)[0] for u in shape)
    reflected = tuple(orientation(u)[1] for u in reversed(shape))
    both = tuple(orientation(u)[0] for u in reflected)
    return {s[k:]+s[:k] for s in (shape,inverse,reflected,both)
            for k in range(len(shape))}


def verify():
    covered = {}
    n = 18
    count = 0
    with gzip.open(Path(__file__).with_name("antipodal_triples_18.txt.gz"),"rt") as data:
        for line in data:
            symbols,*letters = line.split()
            sigma = [int(s,36) for s in symbols]
            shape = tuple(tuple(v-i for v in sigma[i:i+3]) for i in range(0,n,3))
            assert len(sigma) == n and all(u in UNITS for u in shape)
            odd = sum(u[i]>u[j] for u in shape for j in range(3) for i in range(j)) % 2
            word = tuple(map(int,letters))
            assert len(word) == 27+odd and all(1 <= abs(v) <= n for v in word)
            end = apply_affine([(v+9) % n for v in sigma],word)
            assert [v % n for v in end] == list(range(n))
            equivalents = orbit(shape)
            assert equivalents.isdisjoint(covered)
            covered.update(dict.fromkeys(equivalents,len(word)))
            count += 1
    assert covered.keys() == set(product(UNITS, repeat=6))
    assert Counter(covered.values()) == {27:23328,28:23328}
    print(f"{count:,} physical words prove exact distances on "
          f"{len(covered):,} antipodal arrangements; {dict(Counter(covered.values()))}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
