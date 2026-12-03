"""Reproduce the finite base and the extension tests for crossing chord matchings."""
import argparse
import gzip
from collections import Counter
from functools import cache
from itertools import combinations, product
from pathlib import Path
from random import Random

from verify_sparse_crossing import circle, replay, run_seams
from wrapped4_chord_families import excess
from wrapped4_growth import all_cut_bounds, envelope, inflate_crossing_pairs


def canonical(gaps):
    gaps = tuple(gaps)
    return min(row[i:]+row[:i] for row in (gaps, gaps[::-1]) for i in range(len(row)))


def matched_runs(gaps):
    """Two equal consecutive moving runs between each pair of successive fixed-site events."""
    k = sum(gaps)//2
    movers, events = [], set()
    site = 0
    for count in gaps:
        events.add(len(movers)%k)
        movers.extend(range(site+1,site+count+1))
        site += 1+count
    starts = sorted(events)
    return [[(movers[i],movers[i+k]) for i in range(a,b)]
            for a,b in zip(starts,starts[1:]+[k])]


def directional_bound(gaps):
    """Test (72) at all matched ranks, allowing fixed sites on either side of each cut."""
    mask = ''.join('0'+'1'*x for x in gaps)
    n = len(mask)
    ones = [i for i,v in enumerate(mask) if v=='1']
    k = len(ones)//2
    circle_bits = mask*2
    limit = len(gaps)**2//4+4-2*(k%3!=0)
    for j in range(k):
        x,y = ones[j],ones[j+k]
        a = (x-ones[j-1]-1)%n
        b = (y-ones[j+k-1]-1)%n
        for u in range(x-a,x+1):
            for v in range(y-b,y+1):
                start, split = u%n, u%n+v-u
                if excess(circle_bits[start:split])+excess(circle_bits[split:start+n]) <= limit:
                    return True
    return False


def permitted_pairs(gaps, word):
    n = sum(gaps)+len(gaps)
    bounds = all_cut_bounds(envelope(n,word))
    options = []
    for group in matched_runs(gaps):
        x,y = group[-1]
        eligible = []
        for x,y in group+[((x+1)%n,(y+1)%n)]:
            for a,b in ((x,y),(y,x)):
                delta = (b-a)%n
                if 2*delta <= n and bounds[a][1]<=a+delta and bounds[b][0]>=b-delta:
                    eligible.append((a,b))
        options.append(eligible)

    def choose(i, used):
        if i == len(options):
            return []
        for a,b in options[i]:
            if a not in used and b not in used:
                suffix = choose(i+1,used|{a,b})
                if suffix is not None:
                    return [(a,b)]+suffix
        return None
    pairs = choose(0,set())
    if pairs is not None:
        for j,(a,b) in enumerate(pairs):
            for c,d in pairs[:j]:
                assert ((c-a)%n < (b-a)%n) != ((d-a)%n < (b-a)%n)
    return pairs


def enlarged_mask(gaps, pairs):
    mask = ''.join('0'+'1'*x for x in gaps)
    counts = Counter(d for pair in pairs for d in pair)
    return ''.join('111'*counts[i]+v for i,v in enumerate(mask))


def children(gaps):
    result = set()
    for group in matched_runs(gaps):
        bits = enlarged_mask(gaps,[group[0]])
        i = bits.index('0')
        row = (bits[i:]+bits[:i])[1:].split('0')
        result.add(canonical(tuple(map(len,row))))
    return result


def exercise(gaps, word, pairs, rng):
    copies = [p for p in pairs for _ in range(rng.randint(1,3))]
    bits = enlarged_mask(gaps,copies)
    movers = [i for i,v in enumerate(bits) if v=='1']
    k = len(movers)//2
    p = list(range(len(bits)))
    for i,j in zip(movers,movers[k:]):
        p[i],p[j] = j,i
    n = sum(gaps)+len(gaps)
    replay(p,inflate_crossing_pairs(n,word,copies))


def physical_roots(f):
    """An independent reference enumeration via subsets of physical circle sites."""
    minimum = (21-f)//2
    for k in range(minimum,max(3*f,minimum+2)+1):
        n = 2*k+f
        for sites in combinations(range(1,n),f-1):
            pos = (0,*sites,n)
            gaps = tuple(b-a-1 for a,b in zip(pos,pos[1:]))
            if gaps != canonical(gaps):
                continue
            if k<=minimum+2 or all(len(r)<=3 for r in matched_runs(gaps)):
                yield gaps


def verify(f, path, direct=False):
    rng = Random(254381+f)
    words = {}
    counts = Counter()
    archive = Path(__file__).with_name('crossing_pair_words.txt.gz')
    with gzip.open(archive,'rt') as records:
        for line in records:
            kind, fixed, *numbers = line.split()
            if int(fixed) != f:
                continue
            values = list(map(int,numbers))
            g,word = tuple(values[:f]),values[f:]
            assert canonical(g)==g and g not in words and kind in ('G','L')
            p = circle(g)
            if word:
                replay(p,word)
            else:
                assert kind=='L' and run_seams(p)
            if kind=='G':
                pairs = permitted_pairs(g,word)
                assert pairs is not None, g
                if counts[kind]%67==0:
                    exercise(g,word,pairs,rng)
            words[g] = kind
            counts[kind] += 1

    @cache
    def covered(g):
        if f%2==0 and g[:f//2]==g[f//2:]:
            return True
        if g in words:
            return words[g]=='G' or all(covered(h) for h in children(g))
        return directional_bound(g)

    small = [tuple(map(int,row.split())) for row in path.read_text().splitlines() if row.strip()]
    assert len(set(small))==len(small)==(205,473,212,86,162,1,147,1)[f-4]
    assert all(len(g)==f and canonical(g)==g and sum(g)%2==0 for g in small)
    residual = {g for g in small if not directional_bound(g)}
    assert len(residual)==(205,455,176,51,20,1,0,0)[f-4]
    assert counts['G']==(197,457,178,51,20,1,0,0)[f-4]
    assert counts['L']==int(f in (5,6))
    assert all(covered(g) for g in residual)
    if direct:
        all_remaining = {g for g in physical_roots(f) if not directional_bound(g)}
        assert all(covered(g) for g in all_remaining)
        print(f'Independent physical reduction at F={f} retains {len(all_remaining)} roots.')
    print(f'F={f}: {len(small)} census exceptions, {len(residual)} after all seams, '
          f'{counts["G"]} extension words, {counts["L"]} branching bases.')


def tables(path):
    with path.open('w') as output:
        for fixed in range(9):
            for row in product(range(3),repeat=fixed+1):
                print(excess('0'.join('1'*j for j in row)),file=output)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest='command',required=True)
    table = subs.add_parser('tables')
    table.add_argument('file',type=Path)
    test = subs.add_parser('verify')
    test.add_argument('fixed',type=int,choices=range(4,12))
    test.add_argument('file',type=Path)
    test.add_argument('--direct',action='store_true')
    args = parser.parse_args()
    if args.command=='tables':
        tables(args.file)
    else:
        verify(args.fixed,args.file,args.direct)
