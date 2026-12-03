"""Verify periodic words and emit the outstanding finite regular-rank charts.

The marked sites form one residue class modulo h. Each moves k marked ranks
forward before the common physical rotation by b is applied.
"""
from functools import cache
from fractions import Fraction
from math import isqrt
from pathlib import Path
import sys

from verify_period_three import end_allowance
from verify_stable_rate import ordered_band_bound as H
from wrapped4_paired_blocks import replay


@cache
def mask(h):
    period = 30 if h == 5 else 6
    return tuple(int(not (j//h < 5 and 1 <= j%h <= 3)) for j in range(period))


def front_shape(h, k, start, count):
    bits = mask(h)
    period = len(bits)
    selected = [i for i,bit in enumerate(bits) if bit]
    def coord(rank):
        cycle, residue = divmod(rank,len(selected))
        return period*cycle+selected[residue]
    first = coord(start)
    sources = []
    for r in range(start,start+count):
        v = coord(r)
        sources.append(v-h*k if v%h == 0 else v)
    ranks = {v:j for j,v in enumerate(sources)}
    positions = []
    for i in range(min(sources),max(sources)+1):
        target = i+h*k if i%h == 0 else i
        if bits[i % period] and target < first:
            continue
        positions.append(ranks.get(i,-1))
    def number_blanks(slots):
        following = iter(range(count,count+len(slots)))
        return tuple(next(following) if v < 0 else v for v in slots)
    reduced = []
    gap = 0
    for v in positions:
        if v == -1:
            gap += 1
        else:
            reduced.extend([-1]*(gap % 3))
            reduced.append(v)
            gap = 0
    return first, number_blanks(positions), number_blanks(reduced)


@cache
def banks():
    plans = {}
    text = Path(__file__).with_name('regular_rank_batches.txt').read_text()
    for line in text.splitlines():
        header,pattern,letters = line.split('|')
        h,k,start,count = map(int,header.split())
        shape = tuple(map(int,pattern.split()))
        word = tuple(map(int,letters.split()))
        first,full,reduced = front_shape(h,k,start,count)
        assert shape in (full,reduced) and replay(shape,word,False) == list(range(len(shape)))
        assert count % 3 == 0 and 2*count % len(mask(h)) == 0
        cost = 3*len(word)-sum(x>y for i,x in enumerate(shape) for y in shape[i+1:])
        assert Fraction(h*cost,2*count) <= k-1
        assert (h,k) not in plans
        plans[h,k] = first,count,cost
    assert set(plans) == {(h,k) for h in (5,6) for k in range(1,2*h+1)}
    return plans


def middle_cost(h,m,k,b):
    n = h*m
    bits = mask(h)
    period = len(bits)
    half = period//2
    fixed_selected = half-period//h
    changed = b - (n//period*half+sum(bits[:n%period])-k)
    per_period = half if changed >= 0 else fixed_selected
    prefix = min(n, period*((abs(changed)+per_period-1)//per_period))
    left = prefix+2*h*k
    right = n-2*h*k
    start, count, cost = banks()[h,k]
    front_start = left+(start-left)%period
    back_start = left+(-left)%period
    front = max(0,(right-front_start)//(2*count))
    back = max(0,(right-back_start)//period)
    missing_front = b-front*count
    missing_back = n-b-back*half
    assert min(missing_front,missing_back) >= 0
    return front*cost+end_allowance(missing_front)+end_allowance(missing_back)


def finite_inputs():
    for h in (5,6):
        for m in range(7,1100):
            n = h*m
            top = n*n//4
            cap = (top+4)//3
            uniform = (16*n+220)//9
            for k in range(1,m//2+1):
                q = k*(m-k)
                if q >= uniform:
                    break
                width = isqrt(4*(uniform-q)+8)
                for b in range(max(m-k,(n-width)//2), min(n-k,(n+width)//2)+1):
                    adjacent = b*(n-b)-q
                    budget = 3*(cap-((cap-adjacent)%2)+2)-1-adjacent
                    if H(b)+H(n-b) <= budget:
                        continue
                    if (h,k) in banks() and middle_cost(h,m,k,b) <= budget:
                        continue
                    yield h,m,k,b


def fifty_site_word():
    from wrapped4_general import minimum_lift, outgoing_counts
    from wrapped4_intervals import check, concatenate, physical_word

    pieces = []
    for line in Path(__file__).with_name('regular_rank_fifty.txt').read_text().splitlines():
        n,b,split,*word = map(int,line.split())
        relative = tuple(i//5*5+(i%5-1) % 5 for i in range(n))
        tile = relative,b,word[:split],word[split:]
        check(tile)
        pieces.append(tile)
    joined = concatenate(pieces)
    p = [(i+25+5*(i%5==0)) % 50 for i in range(50)]
    word = physical_word(joined)
    assert len(word) == 206 and replay(p,word,True) == list(range(50))
    assert sum(outgoing_counts(minimum_lift(p))) == 616


if __name__ == '__main__':
    fifty_site_word()
    counts = {}
    for row in finite_inputs():
        print(*row)
        h,m,k,_ = row
        count,last = counts.get((h,k),(0,0))
        counts[h,k] = count+1, max(last,m)
    assert sum(count for count,_ in counts.values()) == 30354
    print('Verified 22 periodic words, the fifty-site word, and 30,354 finite charts.',file=sys.stderr)
