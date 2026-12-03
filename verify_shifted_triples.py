"""Verify the finite certificates and budget inequalities for every physical site offset."""

from itertools import product
import random

from verify_triple_tiles import turn
from wrapped4_shifted_triples import (
    cap, finite_limit, literals, shift_records, sorting_word,
)
from wrapped4_triple_tiles import ODD, catalogue, centers, labels, parity


def verify():
    count = 0
    for t,b,a,c in shift_records():
        n = 3*len(t)
        assert all(v in range(6) for v in t) and 0 < b < n and b%3
        state = list(labels(t))
        for g in a:
            turn(state,g)
        state = state[b:]+state[:b]
        for g in c:
            turn(state,g)
        assert state == list(range(n))
        count += 1

    fractional = {key:len(a)+len(c) for key,(a,c) in literals().items()}
    ordinary = catalogue()[0]
    def supported(t,b):
        return b in centers(len(t)) and (len(t)>=4 or (t,b) in ordinary)

    proved = 0
    for k,offsets in ((4,(1,2,4,5)),(5,(1,2,4,5,7)),(6,(7,8)),(7,(10,))):
        for t in product(range(6),repeat=k):
            for b in offsets:
                lim = finite_limit(k,b,parity(t))
                ok = fractional.get((t,b),999) <= lim
                if not ok:
                    for j in range(1,k):
                        for e in centers(j):
                            off = b-3*e
                            for start in (0,k-j):
                                inner = t[start:start+j]
                                outer = t[:start]+t[start+j:]
                                charge = fractional.get((outer,off),999)
                                if supported(inner,e) and (charge+3*e*(j-e)+parity(inner)
                                        +off*(j-e)+(3*(k-j)-off)*e <= lim and charge < 999):
                                    ok = True
                            if ok:
                                break
                        if ok:
                            break
                assert ok,(t,b)
                proved += 1

    even = (0,3,4)
    odd = tuple(sorted(ODD))
    exceptions = []
    for t in product(even,odd,odd,odd,even,odd,odd,odd):
        if any(not parity(s) and supported(s,j//2) for i in range(8) for j in (1,2,3)
               for s in [(t[i:]+t[:i])[:j]]):
            continue
        exceptions.append(t)
        assert any(fractional.get(((t[i:]+t[:i])[:4],4),999)<=11 for i in range(8))
    assert exceptions == [(3,1,5,2)*2]

    rng = random.Random(847251)
    samples = [(3,1,5,2)*2]
    for m in range(4,34):
        samples += [tuple(rng.randrange(6) for i in range(m)),
                    tuple(rng.choice(odd if i%4 else even) for i in range(m)),
                    tuple(rng.choice(even if i%4 else odd) for i in range(m)),
                    tuple(rng.choice(odd if i%2 else even) for i in range(m)),
                    tuple(rng.choice(odd) for i in range(m))]
    paths = moves = 0
    for t in samples:
        n = 3*len(t)
        for b in range(n):
            if b%3 == 0:
                continue
            w = sorting_word(t,b)
            s = [(z+b)%n for z in labels(t)]
            for g in w:
                turn(s,g,cyclic=True)
            assert s == list(range(n)) and len(w) <= cap(n)
            paths += 1
            moves += len(w)
    print(f"{count:,} shifted-interval words, {proved:,} finite (shape,offset) gates, "
          f"6,561 periodic cases. {paths:,} physical paths replayed, {moves:,} moves.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
