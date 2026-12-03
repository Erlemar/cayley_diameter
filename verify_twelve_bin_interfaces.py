"""Verify the two interface words of every extreme twelve-site interval.

The gzip file stores a relative order and a count, followed by entries
(front length, back length, signed front letters, signed back letters).
Both words are linear. With --tables also check exactly which inputs
belong to the extreme layer and the full six-by-six exchange identity.
"""
from collections import Counter
from itertools import permutations
from pathlib import Path
import argparse
import gzip
import mmap

from verify_triple_tiles import turn
from verify_weighted_bins import TwelveSiteWords
from wrapped4_general import shifted
from wrapped4_intervals import check, common_cut, insert_many


def inversions(p):
    return sum(x>y for i,x in enumerate(p) for y in p[i+1:])


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def compatible(a,b):
    return any(u+v+2*((i//3+j%3)%3+(i%3+j//3)%3)<=72
               for i,u in enumerate(a) for j,v in enumerate(b) if u<42 and v<42)


def entries():
    with gzip.open(Path(__file__).with_name('twelve_bin_interfaces.txt.gz'),'rt') as source:
        for line in source:
            name,num,*columns = line.split()
            values = list(map(int,columns))
            sigma = tuple(int(c,16) for c in name)
            p = 0
            words = {}
            for _ in range(int(num)):
                left,right = values[p:p+2]
                p += 2
                front = tuple(values[p:p+left])
                back = tuple(values[p+left:p+left+right])
                p += left+right
                residual = list(sigma)
                for move in front:
                    turn(residual,move)
                backmap = list(range(12))
                for move in back:
                    turn(backmap,move)
                residual = [backmap[x] for x in residual]
                alpha = tuple(x-6 for x in residual[:6])
                beta = tuple(residual[6:])
                assert sorted(alpha)==sorted(beta)==list(range(6))
                a,b = inversions(alpha),inversions(beta)
                index = 3*(a%3)+b%3
                score = 3*(left+right)+a+b
                assert index not in words and score <= 41
                words[index] = (score,alpha,beta,front,back)
            assert p == len(values)
            yield sigma,words


def check_tables(directory, orders):
    tables = TwelveSiteWords(directory)
    six = list(permutations(range(6)))
    weights = [inversions(p) for p in six]
    high_first = tables.masks[63<<6]*720*720
    for i,u in enumerate(weights):
        for j,v in enumerate(weights):
            total = u+v
            assert tables.dist[high_first+720*i+j] == 12+total//3+total%3
    ids = set()
    for p in orders:
        q = inverse(p)
        mask = sum(1<<i for i,x in enumerate(q) if x<6)
        low = tables.ranks[tuple(x for x in q if x<6)]
        high = tables.ranks[tuple(x-6 for x in q if x>=6)]
        ids.add((720*tables.masks[mask]+low)*720+high)
    with (Path(directory)/'w4_packet_radius_6.bin').open('rb') as source:
        center = mmap.mmap(source.fileno(),0,access=mmap.ACCESS_READ)
        found = set()
        i = center.find(bytes([13]))
        while i>=0:
            found.add(i)
            i = center.find(bytes([13]),i+1)
    assert found == ids
    return tables


def assemble(first,second,tables):
    u,U = first
    v,V = second
    for i,(k,a,b,p,q) in U.items():
        for j,(k2,c,d,r,s) in V.items():
            if k+k2+2*((i//3+j%3)%3+(i%3+j//3)%3)>72:
                continue
            middle = tables.word(tuple(6+x for x in b)+c,0,12)
            outer = tables.word(tuple(6+x for x in d)+a,0,12)
            front = list(p)+list(shifted(r,12,24))+list(shifted(middle,6,24))
            back = list(shifted(outer,6,24))+list(q)+list(shifted(s,12,24))
            tile = u+tuple(12+x for x in v),12,front,back
            check(tile)
            assert len(front)+len(back)<=48 and common_cut(tile,12)
            return tile
    raise ValueError("No compatible interface")


def verify(directory=None):
    profiles = {}
    counts = Counter()
    samples = []
    word_count = 0
    for u,words in entries():
        assert u not in profiles and inversions(u)%2 == 1
        profile = tuple(words[i][0] if i in words else 255 for i in range(9))
        profiles[u] = profile
        if not counts[profile]:
            samples.append((u,words))
        counts[profile] += 1
        word_count += len(words)
    assert len(profiles)==15815
    failures = sum(x*y for a,x in counts.items() for b,y in counts.items() if not compatible(a,b))
    exceptions = {a for a in counts if any(not compatible(a,b) for b in counts)}
    exceptional_orders = {p for p,a in profiles.items() if a in exceptions}
    print(word_count,'local words;',len(counts),'price profiles')
    print(len(profiles)**2-failures,'of',len(profiles)**2,'ordered extreme pairs covered;',
          len(exceptional_orders),'orders have a missing partner')
    components = Counter()
    for p in exceptional_orders:
        cuts = [0]+[i for i in range(1,13) if max(p[:i])==i-1]
        lengths = [v-u for u,v in zip(cuts,cuts[1:])]
        assert sum(w>3 for w in lengths)<=1
        components[max(lengths)] += 1
    print('Maximum component sizes among those orders',dict(sorted(components.items())))
    if directory:
        tables = check_tables(directory,profiles)
        complete = 0
        for first in samples:
            for other in samples:
                if compatible(profiles[first[0]],profiles[other[0]]):
                    tile = assemble(first,other,tables)
                    if not complete:
                        check(insert_many(tile,[(12,tile)]))
                    complete += 1
        print('Replayed',complete,'guarded representatives, the nesting, and all 518400 exchange prices')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--tables',help='directory with the 0 and 6 offset census arrays')
    verify(parser.parse_args().tables)
