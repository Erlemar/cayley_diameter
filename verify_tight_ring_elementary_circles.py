"""Certify all cyclic orders of elementary intervals at total excess one through ten."""
from argparse import ArgumentParser
from functools import cache
from gzip import decompress
from math import comb, gcd
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_ordered_tiles import (
    Chart, basic_chart, cost, elementary, join, physical, rectangle_cost, rotation_budget, shifted,
)

LEDGER = Path(__file__).with_name('tight_ring_elementary_circle_words.txt.gz')
# Residue necklaces, extension nodes, divisible-by-three nodes, triple bounds,
# individual chart tilings, small circumference nodes, uncovered nodes.
CENSUS = (
    (6,7,2,4,0,1,0), (27,39,9,25,3,2,0), (118,140,42,93,3,2,0),
    (615,659,205,446,5,3,0), (3366,3661,1122,2513,23,3,0),
    (19683,20591,6573,13821,193,4,0), (117654,118576,39218,79341,13,4,0),
    (720915,725168,240305,484798,60,5,0), (4483814,4492731,1494658,2998031,37,5,0),
    (28249227,28277107,9416409,18860692,0,6,0),
)


def read_charts():
    charts = {}
    moves = 0
    for line in decompress(LEDGER.read_bytes()).decode().splitlines():
        h,front,back = line.split('|')
        k = tuple(map(int,h.split()))
        q,n = len(k),len(k)+sum(k)
        assert 2 <= q <= 12 and min(k) >= 1 and sum(k)-q <= 10 and k not in charts
        f,b = list(map(int,front.split())),list(map(int,back.split()))
        assert all(1 <= abs(g) <= n-3 for g in f+b)
        physical([(x+q)%n for x in elementary(k)], f+list(shifted(b,q,n)))
        charts[k] = Chart(n,q,f,b)
        moves += len(f)+len(b)
    assert (len(charts), moves) == (5361,119108)
    return charts


def residue_necklaces(d):
    result = 0
    for j in range(1,d+1):
        fixed = 0
        for rotation in range(j):
            groups = gcd(j,rotation)
            repeat = j//groups
            if d%repeat == 0:
                fixed += 6**groups * comb(d//repeat-1,groups-1)
        assert fixed%j == 0
        result += fixed//j
    return result


def prices(charts):
    for k,chart in sorted(charts.items()):
        code = 0
        for x in k:
            code = 16*code+x-1
        yield f'{len(k)} {code} {3*cost(chart)-len(k)*sum(k)}\n'


def line_bound(weights):
    triples=[sum(weights[i:i+3]) for i in range(0,len(weights),3)]
    dp=[0]
    for i,x in enumerate(triples):
        charge=1 if x==0 else x-1
        dp.append(dp[-1]+charge)
        if i and x==triples[i-1]==0:
            dp[-1]=min(dp[-1],dp[-3])
    marks=[i//3 for i,x in enumerate(weights) if x]
    if not marks:
        formula=len(triples)%2
    else:
        loss=(marks[0]%2==0)+(marks[-1]%2==(len(triples)-1)%2)
        loss+=sum((j-i)%2 for i,j in zip(marks,marks[1:]))
        formula=sum(weights)+1-loss
    assert formula==dp[-1]


def replay_examples(charts):
    @cache
    def local(k):
        if len(k)==1:
            return Chart(1+k[0],1,[],[])
        entry=charts.get(k)
        if len(k)==3:
            candidate=basic_chart(k)
            if entry is None or cost(candidate)<cost(entry):
                return candidate
        return entry

    def replay(k):
        m,K=len(k),sum(k)
        limit=3*rotation_budget(m+K)-m*K
        quotas=(1,4,7,10) if m%3==1 else (5,8,11)
        for i in range(m):
            a=k[i:]+k[:i]
            for q in quotas:
                if q>=m:continue
                tile=local(a[:q])
                if tile is None:continue
                bulk=a[q:];line_bound([x-1 for x in bulk])
                best={0:(0,[])}
                for end in range(3,len(bulk)+1,3):
                    options=[]
                    for size in (3,6,12):
                        if size>end:continue
                        v=bulk[end-size:end];chart=local(v)
                        if chart is not None:
                            value,parts=best[end-size]
                            options.append((value+3*cost(chart)-size*sum(v),parts+[chart]))
                    best[end]=min(options,key=lambda x:x[0])
                value,parts=best[len(bulk)]
                excess=3*cost(tile)-q*sum(a[:q])+value+3*rectangle_cost(q,sum(bulk))-q*sum(bulk)
                if excess>limit:continue
                reduced=parts[0]
                for other in parts[1:]:reduced=join(reduced,other)
                full=join(tile,reduced)
                assert 3*cost(full)==m*K+excess and cost(full)<=rotation_budget(m+K)
                physical([(x+m)%(m+K) for x in elementary(a)],
                         full.front+list(shifted(full.back,m,m+K)))
                return cost(full)
        raise AssertionError('Failed to construct a labeled sorting word.')

    rng=Random(131121)
    examples=[]
    for d in range(1,11):
        for m in (25,32,55):
            k=[1]*m
            for _ in range(d):k[rng.randrange(m)]+=1
            examples.append(tuple(k))
    return len(examples),sum(replay(k) for k in examples)


def check(native=None):
    charts=read_charts()
    assert all(residue_necklaces(d)==row[0] and sum(row[2:])==row[1] and row[-1]==0
               for d,row in enumerate(CENSUS,1))
    if native:
        with TemporaryDirectory() as temp:
            table=Path(temp)/'prices.txt'
            table.write_text(''.join(prices(charts)))
            for d,expected in enumerate(CENSUS,1):
                output=subprocess.check_output([native,table,str(d)],text=True).strip().split()
                assert output[:4]==['Final',str(d),'0','1'] and tuple(map(int,output[4:]))==expected
    print('Weighted residue necklaces',sum(row[0] for row in CENSUS),
          'extension nodes',sum(row[1] for row in CENSUS))
    print('Replayed 5,361 local charts in 119,108 turns. Joined circles and physical turns',
          replay_examples(charts))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--kernel',type=Path,help='Build and run the native weighted-necklace census.')
    args=parser.parse_args()
    check(args.kernel.resolve() if args.kernel else None)
