"""Verify the rotation-area bound at six runs with minimum width two or three."""

import argparse
import gzip
from itertools import accumulate, combinations, permutations, product
from math import comb
from pathlib import Path

from verify_five_run_steps import replay
from wrapped4_growth import all_cut_bounds, envelope, inflated_permutation, inflate_word
from wrapped4_runs import sorting_word


def compositions(size, count, minimum):
    if count == 1:
        yield (size,)
        return
    for first in range(minimum,size-minimum*(count-1)+1):
        for rest in compositions(size-first,count-1,minimum):
            yield (first,*rest)


def layout(order, boundaries, gaps, selected):
    m = len(order)
    n = m+sum(gaps)
    positions = []
    cuts = []
    spacing = 0
    sizes = dict(zip(boundaries,gaps))
    for i in range(m):
        positions.append(i+spacing)
        if i+1 in sizes:
            gap = sizes[i+1]
            cuts.append([(i+spacing+1+j)%n for j in range(gap+1)])
            spacing += gap
    relative = list(range(n))
    for i,value in enumerate(order):
        relative[positions[i]] = positions[value]
    b = sum(i<value for i,value in enumerate(order))+selected
    return [(v+b)%n for v in relative], b, cuts


def shapes(minimum,low,high,runs=6,fixed_counts=(1,2)):
    found = {}
    for f in fixed_counts:
        k = runs-f
        orders = list(permutations(range(k)))
        for m in range(minimum*k,high+k//2+1):
            for widths in compositions(m,k,minimum):
                source = tuple(accumulate(widths,initial=0))
                for blocks in orders:
                    target = tuple(accumulate((widths[i] for i in blocks),initial=0))
                    starts = [target[blocks.index(i)] for i in range(k)]
                    displacement = [start-old for start,old in zip(starts,source)]
                    if 0 in displacement:
                        continue
                    inv = sum(widths[i]*widths[j] for i in range(k) for j in range(i+1,k)
                              if starts[i]>starts[j])
                    q = sum(w*abs(d) for w,d in zip(widths,displacement))-inv
                    if not low<=q<=high:
                        continue
                    order = tuple(v for i in range(k) for v in range(starts[i],starts[i]+widths[i]))
                    common = set(source[1:-1]) & set(target[1:-1])
                    for fixed in combinations(sorted(common),f-1):
                        boundaries = (*fixed,m)
                        # Any positive gap lengths give the same run boundaries.
                        p,_,_ = layout(order,boundaries,(3,)*f,0)
                        if sum(p[(i+1)%len(p)]!=(v+1)%len(p) for i,v in enumerate(p)) != runs:
                            continue
                        found[order,boundaries] = q
    return found


def residuals(f):
    result = set()
    for residues in product(range(3),repeat=f):
        r = sum(residues)
        for s,t in product(range(3),repeat=2):
            if (r-s-t)%3:
                continue
            if r>=s+t:
                result.update((residues,left) for left in range(s,r-t+1,3))
            else:
                assert r+3 == s+t
                for j in range(f):
                    gaps = tuple(v+3*(i==j) for i,v in enumerate(residues))
                    result.add((gaps,s))
    return sorted(result)


def cases(minimum=3):
    return [(order,boundaries,gaps,s) for order,boundaries in sorted(shapes(minimum,0,24))
            for gaps,s in residuals(len(boundaries))]


def rectangle_word(case,allowance=1):
    p,b,_ = layout(*case)
    n = len(p)
    goal = (b*(n-b)+allowance)//3
    for origin in range(n):
        for direction in (1,-1):
            translated = [direction*(p[(direction*i+origin)%n]-origin)%n for i in range(n)]
            for inverse in (False,True):
                board = ([translated.index(i) for i in range(n)] if inverse else translated)
                word,_ = sorting_word(board)
                if len(word)>goal:
                    continue
                if inverse:
                    word = [-v for v in reversed(word)]
                result = []
                for v in word:
                    start = abs(v)-1
                    sign = (1 if v>0 else -1)*direction
                    site = origin+start if direction>0 else origin-start-3
                    result.append(sign*(site%n+1))
                replay(p,result)
                return len(result)
    raise ValueError(f'No rectangle word for {case}')


def check_count():
    orders = [(0,*rest) for rest in permutations(range(1,6))]
    count = sum(all((p[(i+1)%6]-p[i])%6 != 1 for i in range(6)) for p in orders)
    assert count == 36
    for n in range(12,18):
        boundaries = sum(all((row[(i+1)%6]-row[i])%n >= 2 for i in range(6))
                         for row in combinations(range(n),6))
        assert n*count*boundaries == 6*n*n*comb(n-7,5)
    assert 6*33**2*comb(26,5) == 429806520


def verify_growing_word(chart,word,allowance,grow):
    order,boundaries,gaps,s = chart
    p,b,cuts = layout(order,boundaries,gaps,s)
    n = len(p)
    assert 3*len(word)<=b*(n-b)+allowance
    replay(p,word)
    bounds = all_cut_bounds(envelope(n,word))
    packets = []
    for gap in cuts:
        packets.append((next(j for j in gap if bounds[j][1]<=j+b),1))
        packets.append((next(j for j in gap if bounds[j][0]>=j+b-n),-1))
    if not grow:
        return 0
    packets.append(packets[0])
    grown_gaps = [g+6+3*(i==0) for i,g in enumerate(gaps)]
    expected,new_b,_ = layout(order,boundaries,grown_gaps,s+3*len(gaps))
    grown = inflated_permutation(p,b,packets)
    size = len(grown)
    assert len(expected)==size and any(
        all((expected[(i+z)%size]-z)%size==grown[i] for i in range(size)) for z in range(size))
    moves = inflate_word(n,b,word,packets)
    assert 3*(len(moves)-len(word))==new_b*(size-new_b)-b*(n-b)
    replay(grown,moves)
    return len(moves)


def verify(minimum):
    check_count()
    charts = cases(minimum)
    total = grown_moves = 0
    seen = set()
    name = 'six_long_run_words.txt.gz' if minimum==3 else 'six_width_two_words.txt.gz'
    with gzip.open(Path(__file__).with_name(name),'rt') as bank:
        for line in bank:
            index,length,*word = map(int,line.split())
            assert 0<=index<len(charts) and index not in seen and len(word)==length
            seen.add(index)
            total += length
            grown_moves += verify_growing_word(charts[index],word,1,index%16==0)
    assert len(seen)==len(charts)
    print('Moving orders with marked gaps',len({v[:2] for v in charts}),'charts',len(charts),
          'seed turns',total,'enlarged turns',grown_moves,flush=True)
    if minimum==2:
        middle = shapes(2,25,30)
        layouts = [(p,c,(2,)*len(c),s) for p,c in middle for s in range(1,2*len(c),2)]
        cost = sum(rectangle_word(case) for case in layouts)
        print('Fixed widths two, defect 25 through 30',len(middle),'orders',len(layouts),
              'odd-quota layouts',cost,'rectangle turns')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--width-two',action='store_true',help='include runs of width two')
    verify(2 if parser.parse_args().width_two else 3)
