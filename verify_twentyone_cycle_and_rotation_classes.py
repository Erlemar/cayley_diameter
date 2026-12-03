"""Count and replay the nine-odd-cycle and neighboring-rotation bounds on 21 sites."""

import argparse
from collections import Counter
from itertools import permutations
from math import comb, factorial, prod
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_odd_cycle_counts import cycle_counts, odd_tour_counter
from verify_twentyone_travel_ranges import PROJECT, prepare_physical


def matched(n, hits):
    rook = [2*n*comb(2*n-i,i)//(2*n-i) for i in range(n+1)]
    total = sum((-1)**(i-hits)*comb(i,hits)*rook[i]*factorial(n-i)
                for i in range(hits,n+1))
    signed = 0
    if n%2:
        for offset, multiplier in ((0,n-2),(1,2)):
            i = hits-offset
            if 0 <= i <= n-1:
                signed += multiplier*(-1)**(n-1-i)*comb(n-1,i)
    assert (total+signed)%2 == 0
    return (total+signed)//2,(total-signed)//2


def partitions(total, minimum=1):
    if not total:
        yield ()
    for first in range(minimum,total+1):
        for rest in partitions(total-first,first):
            yield (first,*rest)


def intersection(n, threshold):
    # Two neighboring pairs share one rotation. Off that rotation the support
    # has at most 2*(n-threshold) sites, so its derangement can be counted directly.
    sums=[1,0]
    for m in range(1,2*(n-threshold)+1):
        stride=m+1
        shift=factorial(m).bit_length()+1
        required=max(0,threshold-n+m)
        for parts in partitions(m):
            runs=len(parts)
            if runs>n-m: continue
            mult=n*factorial(runs)*comb(n-m-1,runs-1)
            mult,rem=divmod(mult,runs*prod(factorial(k) for k in Counter(parts).values()))
            assert rem==0
            sites=[]
            for width in parts:
                start=sites[-1]+2 if sites else 0
                sites.extend(range(start,start+width))
            # Each following row assigns its image on the moved sites.
            size=1<<m
            even=[0]*size; odd=[0]*size
            even[0]=1
            for mask in range(size-1):
                i=mask.bit_count()
                available=(size-1)^mask
                available &= ~(1<<i)
                while available:
                    bit=available & -available; available ^= bit
                    j=bit.bit_length()-1
                    d=(sites[j]-sites[i])%n
                    e=shift*(1 if d==1 else stride if d==n-1 else 0)
                    if (mask>>(j+1)).bit_count()%2:
                        even[mask|bit] += odd[mask]<<e
                        odd[mask|bit] += even[mask]<<e
                    else:
                        even[mask|bit] += even[mask]<<e
                        odd[mask|bit] += odd[mask]<<e
            radix_mask=(1<<shift)-1
            for sign,number in enumerate((even[-1],odd[-1])):
                for left in range(required,m+1):
                    for right in range(required,m-left+1):
                        sums[sign] += mult*((number>>(shift*(left+stride*right))) & radix_mask)
    return tuple(sums)


def rotation_counts(n,threshold):
    counts=[sum(matched(n,k)[sign] for k in range(threshold,n+1)) for sign in (0,1)]
    common=intersection(n,threshold)
    return tuple(n*(t-c) for t,c in zip(counts,common))


def small_rotation_check():
    for n in (5,7):
        h=n-2
        single=Counter(); both=Counter(); union=Counter()
        for p in permutations(range(n)):
            d=Counter((v-i)%n for i,v in enumerate(p))
            sign=sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
            single[d[0]+d[1],sign]+=1
            both[sign]+=d[n-1]+d[0]>=h and d[0]+d[1]>=h
            union[sign]+=any(d[i]+d[(i+1)%n]>=h for i in range(n))
        assert all(tuple(single[k,s] for s in (0,1))==matched(n,k) for k in range(n+1))
        assert intersection(n,h)==(both[0],both[1])
        assert rotation_counts(n,h)==(union[0],union[1])


def counts():
    small_rotation_check()
    fill=odd_tour_counter()
    profiles=((4,0,0),(5,1,0),(6,0,1),(6,2,0))
    high=[(fill(((1<<21)-1)^3,*q,0),fill(((1<<21)-1)^3,*q,1)) for q in profiles]
    assert high==[(515379712,1797140992),(373564928,1394494976),
                  (19796480,76855040),(34282688,135743936)]
    odd_cycles=tuple(sum(cycle_counts(21,o,s) for o in range(9,22,2)) for s in (0,1))
    assert odd_cycles==(3621689111420584,2134467229028820)
    print('Nine or more odd cycles, even and odd',*odd_cycles,flush=True)
    print('Four remaining profiles at travel 124 or 125',21*sum(v[1] for v in high),flush=True)
    print('At least sixteen hits in some neighboring pair, even and odd',*rotation_counts(21,16),flush=True)


def physical(tables,mode):
    with TemporaryDirectory() as temp:
        work=Path(temp)
        env=prepare_physical(tables,{37} if mode=='cycles' else {37,38},False,work)
        compiler=os.environ.get('CXX','c++')
        for kind in (('cycles','rotations') if mode=='all' else (mode,)):
            cycles=kind=='cycles'
            src='verify_twentyone_nine_odd_cycles.cpp' if cycles else 'verify_twentyone_neighboring_rotations.cpp'
            subprocess.run([compiler,'-O3','-std=c++17','-pthread','-I'+str(work),'-I'+str(PROJECT),
                            str(PROJECT/src),str(work/'signed-hall-terminal.cpp'),'-o',str(work/kind)],check=True)
            args=[[work/'graph37',i] for i in range(4)] if cycles else [
                [work/'graph37',work/'graph38',k,0 if k<=5 else 10,10] for k in range(7)]
            stats=[]
            for index,values in enumerate(args):
                output=subprocess.check_output([str(work/kind),*map(str,values)],env=env,cwd=work,text=True)
                line=output.splitlines()[-1]
                assert line.endswith('unresolved 0')
                data=list(map(int,re.findall(r'\d+',line)))
                if cycles:
                    assert line.startswith('Fixed') and data[-3]>=data[-2]
                    stats.append(data[-3:-1])
                else:
                    assert line.startswith('Errors') and data[0]==index
                    assert tuple(data[5:7])==matched(21,21-index)
                    assert sum(data[7:-1])==data[4]*(data[2]-data[1]+1)
                    stats.append([data[-2]])
                print(line,flush=True)
            if cycles:
                assert list(map(sum,zip(*stats)))==[1565383520,100878874]
            else:
                assert sum(v[0] for v in stats[:6])==11997360 and stats[-1]==[131119848]


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay',type=Path,metavar='TABLE_DIRECTORY')
    parser.add_argument('--mode',choices=('all','cycles','rotations'),default='all')
    args=parser.parse_args()
    counts()
    if args.replay: physical(args.replay,args.mode)
