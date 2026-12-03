"""Check the exact maximum for the six-run class with three fixed runs at a rotation."""

import gzip
from itertools import product
from pathlib import Path

from verify_five_run_steps import replay
from wrapped4_growth import all_cut_bounds, envelope, inflated_permutation, inflate_word


def cyclic(gaps):
    return min(gaps, gaps[1:]+gaps[:1], gaps[2:]+gaps[:2])


def layout(width, gaps, selected):
    n = 3*width+sum(gaps)
    b = 2*width+selected
    starts = (0, width+gaps[0], 2*width+gaps[0]+gaps[1])
    relative = list(range(n))
    cuts = []
    for j, start in enumerate(starts):
        dest = starts[(j+1)%3]
        relative[start:start+width] = range(dest,dest+width)
        cuts.append([(start+width+k)%n for k in range(gaps[j]+1)])
    return [(v+b)%n for v in relative], b, cuts


def residual_seeds():
    seeds = set()
    for gaps in product(range(3),repeat=3):
        residues = sum(gaps)
        for left, right in product(range(3),repeat=2):
            if (left+right-residues)%3:
                continue
            if residues >= left+right:
                for selected in range(left,residues-right+1,3):
                    seeds.add((cyclic(gaps),selected))
            else:
                # One of the deleted triples must stay. Either quota could not
                # otherwise retain its residue without making the other negative.
                assert left+right == residues+3
                for j in range(3):
                    kept = tuple(v+3*(i==j) for i,v in enumerate(gaps))
                    seeds.add((cyclic(kept),left))
    return {(x,*g,s) for g,s in seeds for x in range(2,6)}


def children(parent):
    width, *gaps, selected = parent
    out = set()
    for j in range(3):
        grown = cyclic(tuple(v+3*(i==j) for i,v in enumerate(gaps)))
        for extra in (0,3):
            out.add((width,*grown,selected+extra))
    return out


def narrow_three_cycle_cases():
    cases = set()
    for n in range(11,25):
        for first in range(1,n-4):
            for second in range(1,n-3-first):
                gaps = (first,second,n-3-first-second)
                if cyclic(gaps) != gaps:
                    continue
                for b in range(2,n):
                    if min(b,n-b) <= 4:
                        cases.add((1,*gaps,b-2))
    return cases


def maximum(n):
    adjacent = n*n//4-2
    return adjacent//3+adjacent%3


def check_seed(case, word, extend):
    width, g, h, k, s = case
    gaps = (g,h,k)
    p, b, cuts = layout(width,gaps,s)
    n = len(p)
    assert 0 <= s <= sum(gaps)
    replay(p,word)
    if not extend:
        assert len(word) <= maximum(n)
        return 0
    assert 3*len(word) <= b*(n-b)+1
    bounds = all_cut_bounds(envelope(n,word))
    packets = []
    grown_gaps = list(gaps)
    for j, choices in enumerate(cuts):
        right = next(i for i in choices if bounds[i][1] <= i+b)
        left = next(i for i in choices if bounds[i][0] >= i+b-n)
        packets.extend(((right,1),(left,-1)))
        grown_gaps[j] += 6
    # Use unequal width increments as well as both signs in each original gap.
    packets.append(packets[0])
    grown_gaps[0] += 3
    expected, new_b, _ = layout(width,grown_gaps,s+9)
    actual = inflated_permutation(p,b,packets)
    size = len(actual)
    assert len(expected) == size and new_b == b+9
    assert any(all((expected[(i+z)%size]-z)%size == actual[i] for i in range(size))
               for z in range(size))
    grown = inflate_word(n,b,word,packets)
    assert 3*(len(grown)-len(word)) == new_b*(size-new_b)-b*(n-b)
    replay(actual,grown)
    return len(grown)


def verify():
    raw = residual_seeds()
    missing = {(2,0,0,1,1),(2,1,1,1,3)}
    assert missing <= raw and len(raw) == 196
    extra = set.union(*(children(case) for case in missing))
    assert len(extra) == 8 and not extra & raw
    needed = {'G': (raw-missing)|extra, 'N': narrow_three_cycle_cases()}
    counts = dict.fromkeys(needed,0)
    turns = dict.fromkeys(needed,0)
    enlarged = 0
    with gzip.open(Path(__file__).with_name('alternating_six_run_words.txt.gz'),'rt') as bank:
        for line in bank:
            mode,*data = line.split()
            x,g,h,k,s,length,*word = map(int,data)
            case = (x,g,h,k,s)
            assert len(word) == length
            needed[mode].remove(case)
            enlarged += check_seed(case,word,mode=='G')
            counts[mode] += 1
            turns[mode] += length
    assert not any(needed.values())
    print('Growing seeds',counts['G'],'seed turns',turns['G'],'enlarged turns',enlarged)
    print('Narrow three-cycle layouts',counts['N'],'physical turns',turns['N'])
    # The area allowance gives the claimed global integer cap also in the
    # odd-size residue, where the physical rotation and the block cycle are even.
    for n in range(11,200):
        top = n*n//4
        for b in range(n+1):
            area = b*(n-b)
            cap = (area+1)//3
            if n%2:
                cap -= cap%2
            assert cap <= maximum(n)
            if min(b,n-b)>=5:
                assert (area-2)//3+(area-2)%3 <= maximum(n)
        if n>=25:
            assert 4*n+52 <= top


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
