"""Check every no-free tight ring using an independent rotation count and literal turns."""
from argparse import ArgumentParser
from collections import Counter
import gzip
from hashlib import sha256
from math import comb, gcd
from pathlib import Path
from random import Random

from verify_tight_ring_binary_bound import signed_cap
from verify_tight_ring_complete import get_profiles
from verify_tight_ring_small_deficits import HERE, board, physical
from verify_triple_tiles import turn
from wrapped4_binary_excess import binary_bound, binary_word, inversions
from wrapped4_general import insert_left, shifted, undo

DATA='cf70f747fd17f874696edf327eabf2a888ed1fe811846915abd9a15a4f370353'
WORDS='1d231856bb37f0aaf36f3cdb6b48c124f5ada5bfa3441aaf54b32025c9199147'
BEFORE=(39,76,2111,34737,455172,2864408,14125873,23957411,18495519,568982)
AFTER=(39,74,1928,27902,366883,2524536,14125873,16763567,9253391,94402)
LEFT=(26,14,58,173,86,0,85,0,1,0)


def necklaces(b,u,v):
    total=0
    for shift in range(b):
        d=gcd(b,shift);repeat=b//d
        if u%repeat or v%repeat:continue
        total+=comb(d+u//repeat-1,d-1)*comb(d+v//repeat-1,d-1)
    assert total%b==0
    return total//b


def parse(lines):
    rows={};opened=set()
    for line in lines:
        r=line.split()
        if r[0]=='NoFree':
            e,b,*counts=map(int,r[1:])
            assert len(counts)==4 and counts[0]==sum(counts[1:]) and (e,b) not in rows
            rows[e,b]=tuple(counts)
        else:
            tag,e,w=r;assert tag=='Open' and (int(e),w) not in opened
            opened.add((int(e),w))
    return rows,opened


def numerical(rows):
    table=get_profiles()
    before=Counter();after=Counter();layers=Counter()
    # For n>=110 the opened-offset bound before (924) gives (122-n)/3<=4.
    assert 122-110==3*4
    for n in range(21,110):
        for a in range((n+1)//2,n-1):
            b=n-a;e=a-b
            cap=min(2*binary_bound(a,b)+28,2*binary_bound(a+1,b-1)+14,(16*n+204)//9)
            for z in range(e+1):
                h=n+z;area=a*b-h
                if signed_cap(area,cap,n):continue
                assert e<=9
                count=necklaces(b,z,e-z);before[e]+=count
                def opened_at_one(extra_zero):
                    u,v=table[a-1,b-extra_zero],table[a,b]
                    excess=max(u[j]+v[(area+1-j)%3] for j in range(3))
                    return signed_cap(area,16+excess,n)
                if b>e and opened_at_one(1) or b>z and opened_at_one(0):continue
                after[e]+=count;layers[e,b]+=count
    assert tuple(before[i] for i in range(10))==BEFORE and sum(BEFORE)==60504328
    assert tuple(after[i] for i in range(10))==AFTER and sum(AFTER)==43158595
    assert layers=={k:v[0] for k,v in rows.items()}
    print('Burnside counts agree for all',len(layers),'nonempty layers and all 43,158,595 enumerated necklaces.')


def controls():
    rng=Random(281135);seen=Counter();full=0
    for _ in range(180):
        b=rng.randrange(3,14);runs=[(rng.randrange(1,5),rng.randrange(4)) for _ in range(b)]
        def spell(k,v):
            letters=[3]*k+[0]*v;letters[-1]+=1
            return ''.join(map(str,letters))
        word=''.join(spell(k,v) for k,v in runs)
        r,_,p,relative=board(word);a=len(r);n=len(p);right=set(r)
        h=sum(1+int(d)//3 for d in word);right_target={relative[i]%n for i in r}
        assert h==n+sum(k-1 for k,_ in runs)
        assert all(any((x-s)%n<1+int(d)//3 for x,d in zip(r,word)) for s in range(n))
        pos=0
        for k,v in runs:
            start=(pos-1)%n;s=(start+k)%n
            opener=undo(insert_left(start,k,n))
            assert len(opener)==k//3+(0,5,4)[k%3]
            X=''.join('1' if (i+s)%n in (right-{s}|{start}) else '0' for i in range(n))
            Y=''.join('0' if (j+s)%n in right_target else '1' for j in range(n))
            assert X.endswith('11') and X.startswith('0') and (v or X.startswith('00'))
            assert Y.startswith('0') and Y.endswith('1') and '000' not in X and '111' not in Y
            assert inversions(X)+inversions(Y)==a*b-h+k
            if full<90:
                state=list(range(n))
                for g in opener:turn(state,g,cyclic=True)
                expected=list(range(n))
                for u in range(k):expected[(start+u)%n]=(start+u+1)%n
                expected[s]=start
                assert state==expected
                moves=opener+list(shifted(binary_word(X),s,n))+list(shifted(undo(binary_word(Y)),s+b,n))
                physical(p,moves);full+=1
            seen[k]+=1;pos+=k+v+1
    assert len(seen)==4 and full==90
    print('Verified',sum(seen.values()),'source openings and replayed 90 fully labeled open-and-gather routes.')


def check(native):
    raw=(HERE/'tight_ring_all_no_free_census.txt').read_bytes();assert sha256(raw).hexdigest()==DATA
    rows,opened=parse(raw.decode().splitlines())
    if native: assert parse(l for f in native for l in f.read_text().splitlines())==(rows,opened)
    numerical(rows)
    assert len(rows)==282 and tuple(map(sum,zip(*rows.values())))==(43158595,26460916,16697236,443)
    assert tuple(sum(r[3] for (d,b),r in rows.items() if d==e) for e in range(10))==LEFT
    assert Counter((e,len(w)-e) for e,w in opened)==Counter({k:v[3] for k,v in rows.items() if v[3]})
    data=gzip.decompress((HERE/'tight_ring_all_no_free_words.txt.gz').read_bytes())
    assert sha256(data).hexdigest()==WORDS
    priced={};sizes=[]
    for line in data.decode().splitlines():
        header,letters=line.split('|');w,n=header.split();n=int(n)
        r,b,p,_=board(w);e=len(r)-b
        assert (e,w) in opened and (e,w) not in priced and len(p)==n
        assert all(int(c)%3<2 and (int(c)%3==0 or int(w[(i+1)%len(w)])>=3) for i,c in enumerate(w))
        moves=list(map(int,letters.split()))
        assert len(moves)<=(n*n//4+4)//3
        physical(p,moves);priced[e,w]=len(moves);sizes.append(n)
    assert priced.keys()==opened and len(priced)==443 and sum(priced.values())==37600
    assert (min(sizes),max(sizes),max(priced.values()))==(21,96,768)
    controls()
    print('All legal tight rings without a free cut meet the prescribed cap, at every conjectured size.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__);p.add_argument('--layers',type=Path,nargs='+')
    check(p.parse_args().layers)
