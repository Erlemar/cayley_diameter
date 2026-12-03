"""Independently count five finite tight-ring languages and replay their labeled certificates."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

from verify_tight_ring_binary_bound import signed_cap
from verify_tight_ring_complete import excess, get_profiles
from verify_tight_ring_small_deficits import HERE, board, physical
from wrapped4_general import shifted
from wrapped4_growth import all_cut_bounds, envelope
from wrapped4_intervals import check as check_chart, concatenate, insert_physical

TOTALS = {
    22: (170450286, 11985860, 190744, 5087232, 6703490, 4394),
    23: (411503395, 27676612, 364722, 14065665, 13243488, 2737),
    24: (993457080, 64034951, 699250, 37530885, 25795136, 9680),
    25: (2398417559, 148406240, 1342182, 107092995, 39963754, 7309),
    26: (5790292202, 344507802, 2581426, 264455757, 77465434, 5185),
}
LAYERS = '57da29ce14c6578325112e6945d0477d205b09604dc1f137d9dfa25dcf3236d8'
WORDS = '976ef0cf1d5d0c1808ce27ce3c1334df1ce2500b59a1d76dae12811188b480b3'


def legal(u,v):
    return u%3 <= 1+v//3 <= u%3+1+u//3


@lru_cache(None)
def marked(a,b):
    """Transfer counts with a marked first letter, by skip sum and existence of a free seam."""
    counts=Counter()
    for first in range(6):
        states={(first,first%3,1+first//3,False):1}
        for j in range(1,a):
            nxt=Counter()
            for (last,gaps,h,free),number in states.items():
                for digit in range(6):
                    g,skip=digit%3,1+digit//3
                    if not legal(last,digit) or not gaps+g<=b<=gaps+g+2*(a-j-1):
                        continue
                    nxt[digit,gaps+g,h+skip,free or last%3==skip]+=number
            states=nxt
        for (last,gaps,h,free),number in states.items():
            if gaps==b and legal(last,first):
                counts[h,free or last%3==1+first//3]+=number
    return counts


def independent_layer(n,a,table):
    b=n-a
    group=Counter()
    for shift in range(a):
        d=gcd(a,shift)
        repeat=a//d
        if b%repeat:
            continue
        for (h,free),count in marked(d,b//repeat).items():
            group[repeat*h,free]+=count
    assert all(v%a==0 for v in group.values())
    no_free=scalar=necklaces=0
    for (h,free),total in group.items():
        count=total//a
        necklaces+=count
        if not free:
            no_free+=count
        elif signed_cap(a*b-h,excess(table,a,b,h),n):
            scalar+=count
    return sum(marked(a,b).values()),necklaces,no_free,scalar


def parse(rows):
    layers={}
    open_words=set()
    for line in rows:
        tag,ns,*rest=line.split()
        n=int(ns)
        if tag=='Open':
            word,=rest
            assert (n,word) not in open_words
            open_words.add((n,word))
        else:
            assert tag=='Layer'
            a,*counts=map(int,rest)
            assert (n,a) not in layers and len(counts)==6
            assert sum(counts[2:])==counts[1]
            layers[n,a]=tuple(counts)
    return layers,open_words


def verified_data(file,digest):
    data=gzip.decompress((HERE/file).read_bytes())
    assert sha256(data).hexdigest()==digest
    return data.decode('ascii').splitlines()


def protected_insertions(radius):
    records=json.loads((HERE/'tight_ring_finite_insertions.json').read_text())
    assert [len(r['host']) for r in records]==[14,17]
    for row in records:
        host=row['host']
        hb=row['quota']
        word=row['host_word']
        n=len(host)
        assert hb==6 and len(word)=={14:16,17:21}[n]
        physical([(x+hb)%n for x in host],word)
        left,right=all_cut_bounds(envelope(n,word))[0]
        assert left>=hb-n and right<=hb
        tile=(tuple(row['tile']),row['offset'],row['front'],row['back'])
        assert tile[1]==6 and len(tile[0])=={14:12,17:9}[n]
        check_chart(tile)
        for t in (1,2,3,7,11):
            group=concatenate([tile]*t)
            p,moves=insert_physical(host,hb,word,0,group)
            physical(p,moves)
            bound=16+28*t+12*t*t if n==14 else 21+29*t+6*t*t
            assert len(moves)==bound<=(len(p)**2//4+4)//3
            if t==1:
                actual=board(row['word'])[2]
                physical(actual,list(shifted(moves,row['seam'],len(p))))
    counts=(1,18,237,2666,21619,93849,152308,84899,7275,8)
    if radius:
        assert [tuple(map(int,line.split())) for line in radius.read_text().splitlines()]==list(enumerate(counts))
    assert sum(counts)==362880 and sum(counts[:8])==355597
    # The quadratics are increasing beginning at the last tested integer.
    assert min(9*t*t-42*t+41 for t in range(5))>-12 and 9*9-42>0
    assert 9*7**2-66*7+41>-12 and 9*15-66>0
    print('Verified both protected host cuts and ten full insertions through 146 sites.')


def check(native,radius):
    lines=verified_data('tight_ring_finite_census.txt.gz',LAYERS)
    layers,expected=parse(lines)
    if native:
        assert parse(row for path in native for row in path.read_text().splitlines())==(layers,expected)
    table=get_profiles()
    assert set(layers)=={(n,a) for n in TOTALS for a in range((n+2)//3,n)}
    actual=Counter((n,len(w)) for n,w in expected)
    for (n,a),counts in layers.items():
        assert independent_layer(n,a,table)==counts[:4]
        assert actual[n,a]==counts[5]
    for n,summary in TOTALS.items():
        assert tuple(map(sum,zip(*(row for (size,_),row in layers.items() if size==n))))==summary

    found=set()
    turn_counts=Counter()
    for line in verified_data('tight_ring_finite_words.txt.gz',WORDS):
        pair,letters=line.split('|')
        ns,word=pair.split()
        n=int(ns)
        assert (n,word) in expected and (n,word) not in found
        r,b,p,_=board(word)
        assert len(p)==n and n==len(r)+b
        assert word==min(word[i:]+word[:i] for i in range(len(word)))
        moves=list(map(int,letters.split()))
        assert len(moves)<=(n*n//4+4)//3
        physical(p,moves)
        found.add((n,word))
        turn_counts[n]+=len(moves)
    assert found==expected
    for n,t in TOTALS.items():
        print(f'{n} sites, {t[1]:,} necklaces, {t[-1]:,} labeled words and {turn_counts[n]:,} turns.')
    assert sum(turn_counts.values())==1419311
    protected_insertions(radius)
    print('Every prescribed legal tight ring on 22 through 26 sites meets its upper bound.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--layers',type=Path,nargs='+')
    parser.add_argument('--nine-layers',type=Path)
    args=parser.parse_args()
    check(args.layers,args.nine_layers)
