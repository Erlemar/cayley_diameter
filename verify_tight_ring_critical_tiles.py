"""Construct physical words for legal tight rings containing stretches of 12413."""
import argparse
from dataclasses import dataclass
from fractions import Fraction
import gzip
from itertools import product
from pathlib import Path
from random import Random

from verify_tight_ring_charts import ring_from_digits
from verify_tight_ring_period_five import WORDS, relative_order
from verify_triple_tiles import turn
from wrapped4_general import SHORT_LEFT, shifted, undo
from wrapped4_runs import rectangle


PERIOD = '12413'
CRITICAL = {(PERIOD*4)[j:j+12] for j in range(5)}
DETOURS = ('1313101354241312413124131', '131310154012413124131',
           '13131012413124131', '13131014241312413124131', '1313101012413124131')
OFF_PERIOD = '135543112415401131131310'


def cyclic(word, start, length):
    return ''.join(word[(start+i) % len(word)] for i in range(length))


def tiles(word):
    a = len(word)
    pure = [cyclic(word, i-11, 12) in CRITICAL for i in range(a)]
    if all(pure):
        assert a % 5 == 0
        first = next(i for i in range(a) if cyclic(word, i, 5) == PERIOD)
        runs = [(first, a+2)]
    else:
        runs = []
        for i in range(a):
            if pure[i] and not pure[i-1]:
                length = 1
                while pure[(i+length) % a]:
                    length += 1
                # The ten letters before the first pure edge belong to its
                # eleven-letter prefix. They cannot belong to another stretch.
                assert not any(pure[(i-k) % a] for k in range(1, 11))
                runs.append((i-10, length+10))
    result = []
    occupied = set()
    for first, length in runs:
        phase = next(j for j in range(5) if cyclic(word, first+j, 2) == '12')
        start = first+phase
        available = length-phase-2
        for copies in [6]*(available//30) + [3]*((available % 30)//15):
            size = 5*copies
            assert cyclic(word, start, size+2) == PERIOD*copies+'12'
            cells = {(start+i) % a for i in range(size)}
            assert not occupied & cells
            occupied.update(cells)
            result.append((start % a, copies))
            start += size
    outside = a-sum(pure)
    if outside:
        assert a-len(occupied) <= outside+10*len(runs)
    return result, outside, len(runs)


@dataclass
class Chart:
    size: int
    lower: int
    front: list
    back: list


def base_charts():
    charts = {}
    with gzip.open(WORDS, 'rt') as f:
        for line in f:
            header, fwd, back = line.split('|')
            word, copies, seam = header.split()
            if word == PERIOD and int(copies) in (3, 6) and seam == '1':
                copies = int(copies)
                charts[copies] = Chart(10*copies, 5*copies,
                                       list(map(int, fwd.split())), list(map(int, back.split())))
    assert {c:len(x.front)+len(x.back) for c,x in charts.items()} == {3:74, 6:296}
    return charts


def exchange(a, b, start, n):
    if not a or not b:
        return []
    if a+b <= 3:
        move = SHORT_LEFT[max(a,b)]
        return list(shifted(move if b == 1 else undo(move), start, n))
    return rectangle(a, b, start)


def join(x, y):
    if not x.size:
        return y
    if not y.size:
        return x
    n = x.size+y.size
    a, b, c, d = x.size-x.lower, x.lower, y.size-y.lower, y.lower
    front = x.front+list(shifted(y.front,x.size,n))+exchange(a,d,b,n)
    back = exchange(c,b,a,n)+x.back+list(shifted(y.back,x.size,n))
    return Chart(n,b+d,front,back)


def region(items):
    answer = Chart(0,0,[],[])
    for item in items:
        answer = join(answer,item)
    return answer


def trace(word, bases, select=tiles, motif=PERIOD, seam=1, big_saving=12):
    """Check the actual sites, local relative orders, two-part words and physical endpoint."""
    a = len(word)
    right, left, w = ring_from_digits(word)
    b, n = len(left), len(w)
    selections, outside, runs = select(word)
    if not selections:
        return None
    origin = (right[selections[0][0]]+1) % n
    blocks = {((right[j]+1-origin) % n):c for j,c in selections}
    v = [(w[(origin+i)%n]-b-origin) % n for i in range(n)]
    p = [(v[i]+b) % n for i in range(n)]
    fixed = [True]*n
    for i,c in blocks.items():
        m = 10*c
        assert i+m <= n and all(fixed[i:i+m])
        assert v[i:i+m] == [i+x for x in relative_order(motif,c,seam)]
        fixed[i:i+m] = [False]*m
    front = []
    for j in sorted(range(a), key=lambda j:(right[j]-origin)%n):
        i = (right[j]-origin) % n
        if fixed[i]:
            h = 1+int(word[j])//3
            assert i >= h and all(fixed[i-h:i+1]) and v[i] == i-h
            front.extend(shifted(SHORT_LEFT[h], i-h, n))
    for g in front:
        turn(v,g,cyclic=True)
    assert all(x == i for i,x in enumerate(v) if fixed[i])
    for i,c in blocks.items():
        assert v[i:i+10*c] == [i+x for x in relative_order(motif,c,seam)]
    remaining_lower = b-sum(5*c for c in blocks.values())
    assert 0 <= remaining_lower <= sum(fixed)
    regions = [[], []]
    i = 0
    while i < n:
        if i in blocks:
            chart = bases[blocks[i]]
        else:
            assert fixed[i]
            chart = Chart(1, int(remaining_lower>0), [], [])
        regions[int(remaining_lower==0)].append(chart)
        if fixed[i]:
            remaining_lower -= chart.lower
        i += chart.size
    chart = join(region(regions[0]),region(regions[1]))
    assert chart.lower == b and chart.size == n
    physical = front+chart.front+list(shifted(chart.back,b,n))
    for g in physical:
        turn(p,g,cyclic=True)
    assert p == list(range(n))
    k = list(blocks.values()).count(6)
    l = list(blocks.values()).count(3)
    r = a-30*k-15*l
    assert len(front) <= 5*r
    assert 3*len(physical) <= a*b-big_saving*k-3*l+3*len(front)+14
    return n, k, l, r, len(physical)


def thresholds():
    # With a tile, n/5 >= (526/3)*delta + 10 - floor(delta^2/4)
    # suffices. The discrete parabola decreases beyond delta=352 on each parity.
    bound = max(5*(Fraction(526,3)*d + 10 - (d*d//4)) for d in range(355))
    assert bound == 153760
    # Without a tile, a <= 34*delta/3 and n <= 65*delta/3.
    assert (3*153760+64)//65 == 7097
    assert 7097**2//4 >= 340*7097+10
    return int(bound)


def controls():
    assert len({cyclic(PERIOD,i,2) for i in range(5)}) == 5
    assert len(OFF_PERIOD) == 24 and sum(int(x)%3 for x in OFF_PERIOD) == 21
    assert all(cyclic(OFF_PERIOD,i,11) not in {cyclic(PERIOD,j,11) for j in range(5)}
               for i in range(len(OFF_PERIOD)))
    for r,d in enumerate(DETOURS):
        assert len(d)%5 == r and len(d)-sum(int(x)%3 for x in d) == (3,3,3,3,4)[r]
    bases = base_charts()
    # A pure walk rooted at the eleven-letter word 12413124131 appends 24131.
    # Splice two or three nonperiodic returns to exercise separated exceptional gaps.
    rows = []
    for i,d in enumerate(DETOURS):
        for other in (None, DETOURS[(i+2)%5]):
            w = d+'24131'*(10+i)
            if other:
                w += other+'24131'*(8+i)
            pos = (7*i+11) % len(w)
            row = trace(w[pos:]+w[:pos],bases)
            assert row is not None
            rows.append(row)
    for k in (3,6,7,9,11,13):
        rows.append(trace(PERIOD*k,bases))
    # All two-letter joins in an actual word satisfy the grammar inequality.
    rng = Random(281112)
    for _ in range(12):
        varied = rng.choice(DETOURS)+'24131'*rng.randint(5,13)+rng.choice(DETOURS)+'24131'*rng.randint(4,10)
        rows.append(trace(varied,bases))
    assert all(rows)
    print('Physical replays',len(rows),'sites',min(r[0] for r in rows),max(r[0] for r in rows),
          'turns',sum(r[-1] for r in rows),'effective circumference',thresholds())


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--example', action='store_true')
    args = parser.parse_args()
    controls()
    if args.example:
        word = DETOURS[2]+'24131'*126
        row = trace(word,base_charts())
        assert row[-1] <= ((row[0]**2//4)+4)//3
        print('Nonperiodic physical example',row)
