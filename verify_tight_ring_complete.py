"""Check the last finite layers for every closed word in corrected c12."""
from argparse import ArgumentParser
from collections import Counter
import gzip
from hashlib import sha256
from pathlib import Path
from random import Random

from verify_tight_ring_binary_bound import signed_cap
from verify_tight_ring_outside_charges import FACETS
from verify_tight_ring_small_deficits import HERE, board, cut_order, physical
from wrapped4_binary_excess import binary_bound, binary_word, inversions
from wrapped4_general import shifted, undo


LAYER_RANGES = {4:(13,32), 5:(13,40), 6:(14,47), 7:(15,45), 8:(16,37)}
TOTALS = {4:(175,2382,0,0), 5:(17351,96338,24,0), 6:(73723,1061659,1334,12),
          7:(147547,817362,0,1), 8:(9125,54015,0,0)}
PROFILE = '8a0e843207fdaef8c7f1ee12b5e91d3352e8be54c113ead89198647fcdc084cd'
CENSUS = 'ed4503756e63db9a5063f73b628f3bee4b20a122605b0b20f50ececf2eeb5df3'
WORDS = '25e22fe4df07da32d09d870ff4738d06a714e672c90588c2089de8fa6c4c478d'


def get_profiles(native=None):
    data=gzip.decompress((HERE/'tight_ring_binary_profiles.txt.gz').read_bytes())
    assert sha256(data).hexdigest()==PROFILE
    if native is not None: assert native.read_bytes()==data
    table={}
    for row in data.splitlines():
        a,b,*r=map(int,row.split())
        assert len(r)==3 and (a,b) not in table and all(
            x==-1000000 or x>=0 and x%6==2*j for j,x in enumerate(r))
        table[a,b]=r
    assert set(table)=={(a,b) for a in range(1,76) for b in range(1,76)}
    return table


def excess(table,a,b,h):
    row=table[a,b];area=a*b-h
    return max(row[j]+row[(area-j)%3] for j in range(3))


def numeric(table):
    for e,count,high in zip(range(4,10),(203,217,222,110,37,0),(60,75,88,83,66,0)):
        cells=[]
        for a in range(e+2,8*e+1):
            b=a-e;n=a+b
            if n<21:continue
            for h in range(a,2*a+1):
                s=2*n-3*h
                if a+5*s>6*e or any(p*a+q*s>k*e for p,q,k in FACETS):continue
                if not signed_cap(a*b-h,excess(table,a,b,h),n):cells.append((a,n))
        assert len(cells)==count and max((n for _,n in cells),default=0)==high
        if cells:
            lo,hi=LAYER_RANGES[e]
            assert all(lo<=a<=hi for a,_ in cells)
    last=[0,0]
    for n in range(21,71):
        for a in range(2,n-1):
            b=n-a
            if b>2*a or 4*min(a,b)>3*max(a,b):continue
            for h in range(max(a,b),2*a+1):
                if not signed_cap(a*b-h,excess(table,a,b,h),n):last[a<b]=n
                if h>=n:
                    x=min(2*binary_bound(a,b)+28,2*binary_bound(a+1,b-1)+14,(16*n+204)//9)
                    if not signed_cap(a*b-h,x,n):last[a<b]=n
    assert last==[63,63]


def parse(lines):
    rows={};opens=set()
    for line in lines:
        bits=line.split()
        if bits[:1]==['Layer']:
            e,a,*counts=map(int,bits[1:])
            assert len(counts)==4 and min(counts)>=0 and (e,a) not in rows
            rows[e,a]=tuple(counts)
        else:
            tag,d,w=bits;e=int(d)
            assert tag=='Open' and (e,w) not in opens
            opens.add((e,w))
    return rows,opens


def finite(native):
    data=(HERE/'tight_ring_outside_census.txt').read_bytes()
    assert sha256(data).hexdigest()==CENSUS
    rows,opens=parse(data.decode().splitlines())
    if native:
        assert parse(line for path in native for line in path.read_text().splitlines())==(rows,opens)
    assert set(rows)=={(e,a) for e,(lo,hi) in LAYER_RANGES.items() for a in range(lo,hi+1)}
    exceptions=Counter((e,len(w)) for e,w in opens)
    assert all(counts[3]==exceptions[e,a] for (e,a),counts in rows.items())
    for e in LAYER_RANGES:
        assert tuple(map(sum,zip(*(r for (d,a),r in rows.items() if d==e))))==TOTALS[e]
    raw=(HERE/'tight_ring_outside_words.txt').read_bytes()
    assert sha256(raw).hexdigest()==WORDS
    priced={}
    for line in raw.decode().splitlines():
        header,moves=line.split('|');w,n,cap=header.split();n,cap=int(n),int(cap)
        r,b,p,_=board(w);e=len(r)-b;cmd=list(map(int,moves.split()))
        assert w==min(w[i:]+w[:i] for i in range(len(w)))
        assert (e,w) not in priced and len(p)==n and len(cmd)<=cap==(n*n//4+4)//3
        physical(p,cmd);priced[e,w]=len(cmd)
    assert opens<=priced.keys() and len(priced)==39 and sum(priced.values())==1534
    assert len(opens)==13 and sum(priced[k] for k in opens)==494
    assert {w for e,w in opens if e==7}=={'113131313131313'}
    assert priced[7,'113131313131313']==44
    print('All 135 finite layers covered. Replayed 39 physical words, including all 13 final residuals.')


def physical_controls():
    rng=Random(281151);tested=0;replayed=0
    for _ in range(650):
        a=rng.randrange(8,42);digs=[rng.randrange(6)]
        for _ in range(1,a):
            d=digs[-1];digs.append(rng.choice([q for q in range(6) if d%3<=1+q//3<=d%3+1+d//3]))
        if not digs[-1]%3<=1+digs[0]//3<=digs[-1]%3+1+digs[-1]//3:continue
        if sum(d%3 for d in digs)<2:continue
        r,b,p,v=board(''.join(map(str,digs)));n=a+b;h=sum(1+d//3 for d in digs)
        cuts={(r[i]+1)%n for i,d in enumerate(digs) if d%3==1+digs[(i+1)%a]//3}
        for s in range(n):
            free=all((i-s)%n>=1+d//3 for i,d in zip(r,digs))
            assert free==(s in cuts)
            if not free:continue
            u=cut_order(v,s);rr={(i-s)%n for i in r};targets={u[i] for i in rr}
            A=''.join('1' if i in rr else '0' for i in range(n))
            B=''.join('0' if i in targets else '1' for i in range(n))
            C=''.join('1' if c=='0' else '0' for c in reversed(B))
            assert all(z.startswith('0') and z.endswith('1') and '000' not in z for z in (A,C))
            assert inversions(C)==inversions(B) and inversions(A)+inversions(B)==a*b-h
            if replayed<80:
                def word(bits):
                    active=bits.lstrip('0');at=len(bits)-len(active)
                    return binary_word(active.rstrip('1'),at)
                physical(p,list(shifted(word(A),s,n))+list(shifted(undo(word(B)),s+b,n)))
                replayed+=1
            tested+=1
    assert tested>=4000 and replayed==80
    print('Verified',tested,'free seams and replayed 80 full labeled two-part words.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--profiles',type=Path)
    parser.add_argument('--layers',nargs='+',type=Path)
    args=parser.parse_args()
    numeric(get_profiles(args.profiles));finite(args.layers);physical_controls()
    print('The full corrected c12 language meets the prescribed cap. The independent 3/4 ratio threshold is 64.')
