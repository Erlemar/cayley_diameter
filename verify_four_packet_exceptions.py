"""Four independently placed labels among ordered triples, on a circle of size 1 modulo 3."""
import argparse
from collections import Counter
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import permutations,product
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_packet_exceptions import best_rectangles,plan,prices,replay
from verify_five_run_steps import replay as replay_word
from verify_three_exceptions import describe,expanded_orders,canonical
from verify_twentyone_adjacent_layers import PROJECT,build

TABLES=([38],[28,28,28,28],[28,28,16,16,16,28,28],
        [28,28,16,14,16,16,14,16,28,28])


@lru_cache(None)
def donor_price(order,signs,residue):
    best=100
    for flags in product(*[(1,) if s>0 else (0,) if s<0 else (0,1) for s in signs]):
        for d in (0,3,6,9):
            for e in range((residue-sum(flags))%3,d+1,3):
                best=min(best,plan(order,flags,d,e)[0])
    return best


def joint_runs(image,occupied):
    # Three sites at each occupied cut give the same joins as any positive
    # multiple of three there, since the new labels are fixed individually.
    shifts=[];size=0
    for i in range(len(image)):
        if i in occupied:size+=3
        shifts.append(size);size+=1
    p=list(range(size))
    for i,j in enumerate(image):p[shifts[i]]=shifts[j]
    runs=sum(p[(i+1)%size]!=(j+1)%size for i,j in enumerate(p))
    fixed=sum(j==i and p[i-1]!=(i-1)%size for i,j in enumerate(p))
    return runs,fixed


def covered_runs(r,f,q):
    return r<=9 or r==10 and (q<=8 or f==5)


def two_moving_triples():
    # Label zero is a fixed singleton at the cut. Labels four and five
    # are complete triples of opposite displacements.
    layouts={}
    for tail in permutations(range(1,6)):
        singleton_order=tuple(x for x in tail if x<4)
        layouts.setdefault(singleton_order,[]).append((0,*tail))
    counts=Counter()
    for dsts in layouts.values():
        for flags in product((0,1),repeat=4):
            bits=(*flags,1,0)
            for src in layouts[1,2,3]:
                for dst in dsts:
                    if any(dst.index(x)>dst.index(y) and bits[x]<bits[y]
                           for i,x in enumerate(src) for y in src[i+1:]):continue
                    best=100
                    for omit in [(4,5),(4,),(5,),()]:
                        s=tuple(x for x in src if x not in omit)
                        t=tuple(x for x in dst if x not in omit)
                        ranks=tuple(t.index(x)-len(t)*bits[x] for x in s)
                        widths=tuple(1 if x<4 else 3 for x in s)
                        best=min(best,best_rectangles(ranks,widths)[0])
                    counts[best]+=1
    assert sum(counts.values())==13480 and max(counts)==26 and counts[26]==144
    print('Opposite moving triples, verified excess histogram',dict(sorted(counts.items())),flush=True)


def rich_region(records):
    totals=Counter();small=Counter();trials=Counter();extra=Counter()
    for line in records:
        k,*v=map(int,line.split())
        sources,image=tuple(v[:4]),tuple(v[4:])
        q,p,signs,order,cuts=describe(sources,image)
        assert 6<=q<=11 and len(image)==3*k+4
        totals[k]+=1
        if 3*k+sum(s!=0 for s in signs)<=6:
            small[k]+=1;continue
        for n in (121,124,127,130): # one of each possible residue modulo 12
            for b in range(n//2-3,n//2+5):
                area=b*(n-b)-q;theta=n*n//4-area
                if theta>11:continue
                trials[k]+=1
                v=donor_price(order,signs,b%3)
                assert (area+v)%3==0
                if v<=theta+4:continue
                extra[k,q]+=1
                # The seam starts at the retained fixed triple. After erasure
                # cut zero must be occupied. Other common cuts may be empty.
                others=sorted(set(cuts)-{0})
                for used in range(1<<len(others)):
                    occupied={0}|{c for i,c in enumerate(others) if used>>i&1}
                    r,f=joint_runs(image,occupied)
                    assert covered_runs(r,f,q),(k,image,occupied,r,f,q)
    assert totals=={1:332,2:2292,3:1652} and small=={1:90,2:15}
    assert trials=={1:3444,2:24742,3:12728}
    print('Bases by moving triples',dict(totals),'small support',dict(small),
          'quota and size tests',dict(trials),'remaining before run theorem',dict(extra),flush=True)


@lru_cache(None)
def capacity(n,k,q,p,signs,order,b,cell):
    count=(n-4)//3-k;area=b*(n-b)-q;cap=(n*n//4+4)//3
    first_bad=cap+1+((cap+1-area)%2)
    limit=3*first_bad-area-1
    i,j=cell
    seq=tuple((i+r)%4 for r in range(4))
    here=tuple((order[r]-j)%4 for r in seq)
    first_good=count+1
    for flags in product(*[(1,) if s>0 else (0,) if s<0 else (0,1) for s in signs]):
        required=b-3*p-sum(flags)
        if not 0<=required<=3*count:continue
        lower=tuple(flags[r]+(order[r]<j)-(r<i) for r in seq)
        assert all(f in (0,1) for f in lower)
        for g in range(min(3,count,first_good-1)+1):
            if any(0<=required-e<=3*(count-g) and plan(here,lower,3*g,e)[0]<=limit
                   for e in range(required%3,3*g+1,3)):
                first_good=g;break
    return first_good-1


@lru_cache(None)
def windows(k,q,p,signs,order,cells):
    result=[]
    for n in range(22,64,3):
        f=(n-4)//3-k
        if f<0:continue
        first=3*p+signs.count(1);last=n-3*(k-p)-signs.count(-1)
        for b in range(first,last+1):
            theta=n*n//4-b*(n-b)+q
            if not 6<=theta<=(33 if not f else 23):continue
            capacities=tuple(capacity(n,k,q,p,signs,order,b,c) for c in cells)
            if min(capacities)>=0 and sum(capacities)>=f:result.append((n,b,capacities))
    return result


def finite(records,check_totals=False):
    totals=Counter();parents=Counter();orbits=set()
    for line in records:
        k,*v=map(int,line.split());sources,image=tuple(v[:4]),tuple(v[4:])
        q,p,signs,order,cuts=describe(sources,image)
        totals[k,q]+=1
        if 3*k+sum(s!=0 for s in signs)<=6:continue
        cells=tuple(sorted(set(cuts.values())))
        for n,b,caps in windows(k,q,p,signs,order,cells):
            for sigma in expanded_orders(image,cuts,cells,caps,(n-len(image))//3):
                r=sum(sigma[(i+1)%n]!=(j+1)%n for i,j in enumerate(sigma))
                f=sum(j==i and sigma[i-1]!=(i-1)%n for i,j in enumerate(sigma))
                if covered_runs(r,f,q):continue
                parents[n]+=1
                orbits.add(canonical(tuple((v+b)%n for v in sigma)))
    print('Bases',dict(sorted(totals.items())),'surviving parents',dict(sorted(parents.items())),
          'physical orbits',dict(sorted(Counter(map(len,orbits)).items())),flush=True)
    if check_totals:
        assert sum(totals.values())==937243 and sum(parents.values())==23414
        assert Counter(map(len,orbits))=={22:488,25:385,28:493,31:222,34:274,37:82,40:51}
    return orbits


def physical_words(orbits):
    path=PROJECT/'four_independent_packet_words.txt.gz'
    assert sha256(path.read_bytes()).hexdigest()=='6dab039e1299aa2c34c68bd659df3e0c19f584c389adc4155da3bbe343502188'
    checked=set();turns=0
    with gzip.open(path,'rt') as inp:
        for row in inp:
            n,*v=map(int,row.split());p=tuple(v[:n]);length,*word=v[n:]
            assert p not in checked and p in orbits and canonical(p)==p
            assert len(word)==length<=(n*n//4+4)//3 and all(1<=abs(x)<=n for x in word)
            replay_word(p,word);checked.add(p);turns+=length
    assert checked==orbits and (len(checked),turns)==(1995,130540)
    print('Replayed all',len(checked),'finite four-label orbits in',turns,'physical turns',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--finite',nargs=2,type=int,metavar=('LOW','HIGH'))
    mode.add_argument('--all-sizes',action='store_true',help='regenerate the finite complement and replay every word')
    parser.add_argument('--write-open',type=Path)
    args=parser.parse_args()
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'enumerate';build(PROJECT/'enumerate_three_exceptions.cpp',exe)
        lo,hi=args.finite or ((6,23) if args.all_sizes else (6,11))
        if not 6<=lo<=hi<=33:parser.error('The allowed relative defects range from six to 33.')
        proc=subprocess.Popen([exe,'--four',str(lo),str(hi)],text=True,stdout=subprocess.PIPE)
        if args.finite or args.all_sizes:
            if args.all_sizes:two_moving_triples()
            orbits=finite(proc.stdout,args.all_sizes)
            if args.all_sizes:physical_words(orbits)
            if args.write_open:args.write_open.write_text(''.join(' '.join(map(str,row))+'\n' for row in sorted(orbits)))
        else:
            rich_region(proc.stdout)
            for i,row in enumerate(TABLES):
                assert prices(4,3*i)==row
                print('Four-label excess at donor width',3*i,row,flush=True)
            rng=Random(744);turns=0
            for k in range(3,16):
                for _ in range(8):
                    length,excess=replay(rng,4,k)
                    assert excess<=38;turns+=length
            print('Replayed 104 independent four-label words, turns',turns,flush=True)
        assert proc.wait()==0


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    main()
