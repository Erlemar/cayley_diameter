"""Verify the binary charge, finite ordinary seeds, and rings without a free seam."""
from argparse import ArgumentParser
from collections import Counter
import gzip
from hashlib import sha256
from pathlib import Path

from verify_tight_ring_critical_tiles import Chart
from verify_tight_ring_small_deficits import HERE, PURE, board, chart_word, cut_order, physical
from verify_tight_ring_stability import WINDOWS, stream
from verify_triple_tiles import turn
from wrapped4_binary_excess import WEIGHTS, admissible_suffix, binary_bound, local_excess

WEIGHT=(-10,6,22,-25,-9,7)
POTENTIAL='6d3fdb8c36c23337ae1ca94d36ff650a7a0b6e4f6f46d8381e7b0e1b2aed1a26'
CENSUS='326c463816549d1573718c6c32ca08da44f9a16abe53d1b67c2436220d2de9bb'
AUTOMATA=('87f62fe56f5dcaa9f3a58bccd7b0b00e645b336f75bd331d394672c8c8e80640',
          'e54b693c41675c10f6da975d1caaf36860ff1fb34f3075b30f07f46970281a31',
          'fd43dfec2ee371e14e1538fbb3d397725d07f4cdb0e8ef4a4deffa125e6b411d')
NOFREE='547107302f3bff66ed2bf39566374b18ae45a384e086a71d0f5cb6a48bcc7f69'


def load_potential(name,digest,rows):
    raw=gzip.decompress((HERE/name).read_bytes())
    assert sha256(raw).hexdigest()==digest
    values={k:int(v) for k,v in (s.split() for s in raw.splitlines())}
    assert len(values)==rows==len(raw.splitlines())
    return values


def graph(windows,filtered):
    h=load_potential('corrected_tight_ring_binary_potential.txt.gz',POTENTIAL,1088400)
    q=load_potential('tight_ring_no_free_potential.txt.gz',
                     'b889ed42630628ea76360164981ecdc91db72095a6ec82cbe81a9c9d4575b2db',26953)
    sharp='10100111'
    witness={(3*sharp)[i:i+12].encode() for i in range(len(sharp))}
    seen=set();count=0;digest=sha256();subset=[]
    with stream(windows) as f:
        for raw in f:
            w=raw.rstrip();digit=w[-1]-48;count+=1;digest.update(raw)
            assert h.get(w[1:],0)-h.get(w[:-1],0)>=WEIGHT[digit]
            if w in witness:seen.add(w)
            if b'2' in w or b'5' in w or any(w[i] in b'14' and w[i+1] in b'01' for i in range(11)):continue
            assert q.get(w[1:],0)-q.get(w[:-1],0)>=3*(digit%3)-2
            subset.append(raw)
    assert count==7805687 and digest.hexdigest()==WINDOWS and seen==witness
    assert len(subset)==133397 and sha256(b''.join(subset)).hexdigest()==NOFREE
    e=len(sharp)-sum(int(d)%3 for d in sharp)
    S=sum(2+2*(int(d)%3)-3*(1+int(d)//3) for d in sharp)
    assert 5*S+len(sharp)==6*e and e>0
    if filtered:filtered.write_bytes(b''.join(subset))
    print('Verified all 7,805,687 binary potential inequalities, the sharp witness and 133,397 restricted edges.')


def machines(directory):
    for index,weight in enumerate(WEIGHTS):
        states=[''];ids={'':0};rows=[]
        for s in states:
            fields=[str(local_excess(s))]
            for bit in '01':
                w=s+bit;k=admissible_suffix(w,weight)
                child=w[:-k] if k else w
                if child not in ids:ids[child]=len(states);states.append(child)
                fields.extend((str(ids[child]),str(local_excess(w[-k:]) if k else 0)))
            rows.append((s or '-')+' '+' '.join(fields))
        data=('\n'.join(rows)+'\n').encode()
        assert sha256(data).hexdigest()==AUTOMATA[index] and len(states)==(2840 if index==2 else 1034)
        if directory:(directory/f'binary-auto{index}.txt').write_bytes(data)


def signed_cap(area,excess,n):
    j=(area+excess)//3
    return j-(j-area)%2<=(n*n//4+4)//3


def scalar():
    # At a free cut, 15 times the threefold charge is at most 6e-a+400.
    # At e=11 the quadratic already dominates for every a>=e+1, and its slope increases.
    assert all(15*(e*e//4+4)>=5*e+399 for e in (11,12))
    assert 15*5>5*2
    results=[]
    for e in range(11):
        failed=set()
        # A failed size satisfies a<6e+340-15 floor(e^2/4).
        for a in range(e+1,6*e+340-15*(e*e//4)):
            b=a-e;n=a+b
            if n<21:continue
            low=max(a,(10*n+a-6*e+14)//15)
            # Only the two smallest admissible h, one per parity, can maximize the bound.
            if any(not signed_cap(a*b-h,2*binary_bound(a,b),n) for h in range(low,min(2*a,low+1)+1)):
                failed.add(n)
        results.append(max(failed,default=0))
    assert results==[650,589,598,593,532,451,446,295,214,119,0]
    # At a nonfree seam h>=n. Equation (184) alone suffices if n+3 floor(e^2/4)>=152.
    assert 16+2+3*(16*16//4)>=152
    bad=Counter()
    for e in range(1,16):
        for a in range(e+2,3*e+1):
            b=a-e;n=a+b
            if n<21:continue
            x=min(2*binary_bound(a,b)+28,2*binary_bound(a+1,b-1)+14,(16*n+204)//9)
            for h in range(n,2*a+1):
                if not signed_cap(a*b-h,x,n):bad[e]+=1
    assert bad=={5:18,6:35,7:61,8:61,9:11}
    print('Free-seam finite maxima',results,'and all no-free scalar ranges verified.')


def seeds(census):
    raw=gzip.decompress((HERE/'tight_ring_excursion_seed_words.txt.gz').read_bytes())
    assert sha256(raw).hexdigest()=='50ac3bb4670d94e8cc5b204072b53506a8d5c510cd790953846753a158c3a50e'
    seen=set();stats={4:[],5:[]}
    for line in raw.decode().splitlines():
        header,f,bw=line.split('|');w,s=header.split();s=int(s)
        assert w not in seen
        seen.add(w)
        r,b,p,v=board(w);n=len(p);a=len(r);e=a-b
        assert s==(r[-1]+1)%n
        u=cut_order(v,s)
        f,bw=[list(map(int,z.split())) for z in (f,bw)]
        assert all(1<=abs(g)<=n-3 for g in f+bw)
        for g in f:turn(u,g)
        u=u[b:]+u[:b]
        for g in bw:turn(u,g)
        assert u==list(range(n))
        physical(p,chart_word(s,Chart(n,b,f,bw),n))
        J=len(f)+len(bw)
        stats[e].append((n,J,3*J-a*b,(n*n//4+4)//3-J))
    for e,expected in ((4,(204,34,104,85944,0,2)),(5,(3072,35,117,1734056,3,2))):
        g=stats[e]
        assert (len(g),min(s[0] for s in g),max(s[0] for s in g),sum(s[1] for s in g),
                max(s[2] for s in g),min(s[3] for s in g))==expected
    if census:
        raw=census.read_bytes();assert sha256(raw).hexdigest()==CENSUS
        wanted=set();counts=Counter()
        for row in raw.decode().splitlines():
            k,i,j,e,w=row.split();j,e=int(j),int(e)
            assert k=='Return' and i=='0'
            counts[e]+=1
            if e>=4:
                v=w+(PURE[j:] if j else '')
                wanted.update(v+PURE*t for t in range(6))
        assert counts=={3:6,4:34,5:512} and seen==wanted
    print('Replayed 3,276 ordinary seeds and 1,820,000 turns on their prescribed labeled boards.')


def nofree(native):
    raw=(HERE/'tight_ring_no_free_words.txt').read_bytes()
    assert sha256(raw).hexdigest()=='bec95aae8720bb90d1da96abf4dab67fea3da7b03b81c1e125feab669671c43a'
    cases=set()
    for row in raw.decode().splitlines():
        header,body=row.split('|');w,n,cap=header.split();n,cap=int(n),int(cap)
        _,_,p,_=board(w)
        gs=list(map(int,body.split()));assert len(p)==n and len(gs)<=cap==(n*n//4+4)//3
        physical(p,gs);cases.add(w)
    if native:
        raw=native.read_bytes()
        assert sha256(raw).hexdigest()=='0f132a12c12d678ddee089e60d40272f78105b3b26257b4370bb3a3ae6bc7683'
        assert {r.split()[2] for r in raw.decode().splitlines() if r.startswith('Open ')}==cases


def returns(path):
    expected=[(6,15218,213,15160,35696,55264,0),
              (7,223078,133,66637,281347,118475,0),
              (8,3576068,98,54837,301328,27694,0),
              (9,74424773,45,45,270,0,0)]
    if path:
        got=[]
        for line in path.read_text().splitlines():
            kind,*rest=line.split();assert kind=='Returns'
            got.append(tuple(map(int,rest)))
        assert got==expected
    for e,count,cap,kept,scalar,binary,unpriced in expected:
        assert 6*kept==scalar+binary and kept<=count and unpriced==0
        losses=[6*e-a-5*(2*(2*a-e)-3*h)
                for a in range(e+1,8*e+30) for h in range(a,2*a+1)
                if not signed_cap(a*(a-e)-h,2*binary_bound(a,a-e),2*a-e)]
        assert max(losses)==cap
    assert sum(row[1] for row in expected)==78239137
    for e in range(4,10):
        assert min(15*e,(532,451,446,295,214,119)[e-4])<=120
    if path:print('Verified return summary for 78,239,137 excursions of deficits six through nine.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__)
    for k in ('windows','filtered','automata','census','no-free-output','return-output'):ap.add_argument('--'+k,type=Path)
    args=ap.parse_args()
    if args.filtered and not args.windows:ap.error('--filtered requires --windows')
    machines(args.automata);scalar();seeds(args.census);nofree(args.no_free_output);returns(args.return_output)
    if args.windows:graph(args.windows,args.filtered)
