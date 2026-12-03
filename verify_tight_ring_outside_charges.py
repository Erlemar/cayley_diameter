"""Check the three outside graph inequalities, their witnesses and the population-ratio bound."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
from pathlib import Path
from random import Random
from struct import Struct

from verify_tight_ring_binary_bound import signed_cap
from verify_tight_ring_critical_tiles import PERIOD, cyclic
from verify_tight_ring_small_deficits import HERE, board, cut_order
from verify_tight_ring_stability import WINDOWS, stream
from wrapped4_binary_excess import binary_bound, inversions
from wrapped4_general import minimum_lift, outgoing_counts

FACETS=((10,11,38),(5,4,22),(2,1,11))
WITNESSES=('3101110101012','241540113113131011','1124154011311313101543','135543112415401131131310')
DIGEST='1a43930ab516e0a24ad650c94d1c40f139629d4a0ff1d5104948b28c3bc29483'


def verify_graph(windows):
    data=gzip.decompress((HERE/'tight_ring_outside_charges.bin.gz').read_bytes())
    assert sha256(data).hexdigest()==DIGEST
    h={f'{key:011o}'.encode():(u,v,w) for key,u,v,w in Struct('<Qhhh').iter_unpack(data)}
    assert len(h)==1377282
    phases={cyclic(PERIOD,i,11).encode() for i in range(5)}
    wanted={cyclic(w,i,12).encode() for w in WITNESSES for i in range(len(w))}
    found=set();digest=sha256();edges=0;outside=0
    weights=[tuple(p+q*(2+2*(d%3)-3*(1+d//3))-k*(1-d%3) for p,q,k in FACETS) for d in range(6)]
    with stream(windows) as f:
        for raw in f:
            digest.update(raw);w=raw.rstrip();edges+=1
            left,right=w[:-1],w[1:]
            if left in phases or right in phases:continue
            outside+=1
            if w in wanted:found.add(w)
            a,b=h.get(left,(0,0,0)),h.get(right,(0,0,0));c=weights[w[-1]-48]
            assert b[0]-a[0]>=c[0] and b[1]-a[1]>=c[1] and b[2]-a[2]>=c[2]
    assert digest.hexdigest()==WINDOWS and edges==7805687 and outside==7805668 and found==wanted
    points=[]
    for w in WITNESSES:
        a=len(w);b=sum(int(d)%3 for d in w);h=sum(1+int(d)//3 for d in w)
        points.append((a,2*(a+b)-3*h,a-b))
    assert points==[(13,2,4),(18,-6,3),(22,-11,3),(24,-15,3)]
    for i,(p,q,k) in enumerate(FACETS):
        assert all(p*a+q*s==k*e for a,s,e in points[i:i+2])
    print('Verified all three integer potentials on 7,805,668 outside edges and all four equality witnesses.')


def thresholds():
    maxima=[];counts=[]
    for e in range(4,10):
        rows=[]
        for a in range(e+2,8*e+1):
            b=a-e;n=a+b
            if n<21:continue
            for h in range(a,2*a+1):
                s=2*n-3*h
                if a+5*s>6*e or any(p*a+q*s>k*e for p,q,k in FACETS):continue
                if not signed_cap(a*b-h,2*binary_bound(a,b),n):rows.append(n)
        maxima.append(max(rows));counts.append(len(rows))
    assert maxima==[60,75,88,87,78,59] and counts==[249,277,269,169,94,14]
    # For an arbitrary legal tight ring with n<=7d, both h>=max(a,b) and
    # 2n-3h <= 2d. At d>=11 the floor-square inequality holds every two steps.
    for d in (11,12):
        assert 3*(d*d//4+4)>=2*d+80
        assert 3*(d+1)>4
    assert 71+3*(11*11//4)>=152
    assert 155+3*(23*23//4)>=152
    for d in (23,24):
        assert 3*(d*d//4+4)>=14*d+80 and 3*(d+1)>=28
    print('Only sizes at most',max(maxima),'survive inside corrected c12. All legal tight rings of ratio at most 3/4 meet the cap at n>=71.')


def controls():
    # Generate cyclic legal words independently and recover both physical color lists.
    rng=Random(20261128);kept=0
    for trial in range(2200):
        a=rng.randrange(8,68)
        digs=[rng.randrange(6)]
        for _ in range(1,a):
            last=digs[-1]
            digs.append(rng.choice([d for d in range(6) if last%3<=1+d//3<=last%3+1+last//3]))
        if not digs[-1]%3<=1+digs[0]//3<=digs[-1]%3+1+digs[-1]//3:continue
        b=sum(d%3 for d in digs)
        if b<2:continue
        r,b,p,rel=board(''.join(map(str,digs)));n=a+b;h=sum(1+d//3 for d in digs)
        assert h>=max(a,b) and h<=2*a
        assert sum(outgoing_counts(minimum_lift(p)))==a*b-h
        for s in range(n):
            if any((i-s)%n<1+d//3 for i,d in zip(r,digs)):continue
            u=cut_order(rel,s);rr={(i-s)%n for i in r};tt={u[i] for i in rr}
            A=''.join('1' if i in rr else '0' for i in range(n));B=''.join('0' if i in tt else '1' for i in range(n))
            assert inversions(A)+inversions(B)==a*b-h
            break
        else:assert h>=n
        kept+=1
    assert kept>1500


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__);ap.add_argument('--windows',type=Path)
    args=ap.parse_args();thresholds();controls()
    if args.windows:verify_graph(args.windows)
