"""Replay charts for the 982 new corrected round-zero roots and certify arbitrary repetitions."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from dataclasses import dataclass
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from random import Random

from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_critical_tiles import Chart, join
from verify_tight_ring_small_deficits import board, cut_order, physical
from wrapped4_general import shifted

HERE = Path(__file__).resolve().parent
WORDS_HASH = '47b481c0652d66d4fab076e7031e6868f5128d0a9682c6e8eee248c81a860b22'
ROOTS_HASH = '0f04875439fce2c2b0e5e5e4a6c17c06aad83b90ca9be6fc810cc37a8c845b21'


@dataclass
class Block:
    word: str
    offset: int
    height: int
    order: tuple
    triple: Chart
    error: int


def cap(n):
    return (n*n//4+4)//3


def chart_cost(chart):
    return len(chart.front)+len(chart.back)


def replay(order, chart):
    n = chart.size
    assert len(order)==n and all(1<=abs(g)<=n-3 for g in chart.front+chart.back)
    physical([(x+chart.lower)%n for x in order],
             chart.front+list(shifted(chart.back,chart.lower,n)))


def repeat_order(order, copies):
    return tuple(len(order)*j+x for j in range(copies) for x in order)


def all_counts(a,b,costs):
    error = [3*c-j*j*a*b for j,c in enumerate(costs)]
    assert a!=b or error[3]<=0
    # For fixed residue k modulo three, F(k)=3B(Nk)+2-abk^2 is
    # floor((a-b)^2 k^2/4)+4+e with e in {0,1,2}.
    # Once its three-step growth exceeds error[3], induction applies.
    checked=0
    for k in range(1,7+max(0,error[3])):
        n=(a+b)*k
        if n!=9 and n<11:
            continue
        assert (k//3)*error[3]+error[k%3]<=3*cap(n)+2-a*b*k*k
        checked+=1
    return checked


def necklace_hash(roots):
    data=''.join(w+'\n' for w in sorted(roots,key=lambda w:(len(w),w))).encode()
    return sha256(data).hexdigest()


def assembled(blocks):
    """Construct the actual digit word at a common seam and compare its free-cut order."""
    offset=blocks[0].offset
    assert all((t.offset,t.height)==(offset,blocks[0].height) for t in blocks)
    word=''.join(t.word*3 for t in blocks)
    _,q,_,v=board(word)
    order=[]
    for t in blocks:
        start=len(order)
        order.extend(start+x for x in repeat_order(t.order,3))
    assert tuple(cut_order(v,(-offset)%len(v)))==tuple(order)
    chart=blocks[0].triple
    for t in blocks[1:]:
        chart=join(chart,t.triple)
    assert chart.lower==q and chart_cost(chart)<=cap(len(v))
    replay(order,chart)


def verify(roots_file):
    raw=decompress((HERE/'tight_ring_corrected_period_words.txt.gz').read_bytes())
    assert sha256(raw).hexdigest()==WORDS_HASH
    seeds=defaultdict(dict)
    turns=0
    for line in raw.decode('ascii').splitlines():
        head,front,back=line.split('|')
        w,seam,k=head.split()
        seam,k=int(seam),int(k)
        assert k not in seeds[w] and k in (1,2,3)
        q=k*sum(int(x)%3 for x in w)
        chart=Chart(k*len(w)+q,q,list(map(int,front.split())),list(map(int,back.split())))
        seeds[w][k]=(seam,chart)
        turns+=chart_cost(chart)
    assert (len(seeds),sum(map(len,seeds.values())),turns)==(982,984,20094)
    assert necklace_hash(seeds)==ROOTS_HASH
    if roots_file:
        assert sha256(roots_file.read_bytes()).hexdigest()==ROOTS_HASH
        assert set(roots_file.read_text().splitlines())==set(seeds)
    groups=defaultdict(list)
    errors=Counter()
    count=0
    for w,certificates in seeds.items():
        assert w==min(w[i:]+w[:i] for i in range(len(w)))
        assert all(w[i:]+w[:i]!=w for i in range(1,len(w)))
        right,b,_,rel=board(w)
        a,n=len(w),len(rel)
        seam,single=certificates[1]
        assert 0<=seam<n and all(i==seam for i,_ in certificates.values())
        u=tuple(cut_order(rel,seam))
        charts={1:single}
        for k in (1,2,3):
            _,q,_,v=board(w*k)
            order=repeat_order(u,k)
            assert tuple(cut_order(v,seam))==order and q==k*b
            if k>1:
                charts[k]=certificates[k][1] if k in certificates else join(charts[k-1],single)
            replay(order,charts[k])
        costs=[0]+[chart_cost(charts[k]) for k in (1,2,3)]
        if len(certificates)==1:
            assert costs[2]==2*costs[1]+2*rectangle_cost(a,b)
            assert costs[3]==costs[2]+costs[1]+rectangle_cost(2*a,b)+rectangle_cost(a,2*b)
        count+=all_counts(a,b,costs)
        delta=3*costs[3]-9*a*b
        sign=(a>b)-(a<b)
        errors[sign,delta<=0]+=1
        pos=min(range(a),key=lambda i:(right[i]-seam)%n)
        offset=(right[pos]-seam)%n
        word=w[pos:]+w[:pos]
        height=1+int(word[0])//3
        assert 1<=height<=offset<=2
        groups[offset,height].append(Block(word,offset,height,u,charts[3],delta))
    print('Primitive necklaces by length',sorted(Counter(map(len,seeds)).items()))
    print('Two-part physical seeds',sum(map(len,seeds.values())),'literal turns',turns,
          'integer thresholds checked',count)
    print('Roots by sign of a-b and nonpositive triple error',sorted(errors.items()))
    assert errors=={(1,True):840,(1,False):114,(0,True):21,(-1,True):4,(-1,False):3}
    rng=Random(20261129)
    examples=0
    for key,blocks in sorted(groups.items()):
        def difference(t):
            return len(t.word)-sum(int(x)%3 for x in t.word)
        eligible=[[t for t in blocks if t.error<=0],
                  [t for t in blocks if difference(t)>=0],
                  [t for t in blocks if difference(t)<=0]]
        print('Seam',key,'roots',len(blocks),'mixing counts',list(map(len,eligible)))
        for pool in eligible:
            if pool:
                for j in range(18):
                    assembled([rng.choice(pool) for _ in range(2+j%3)])
                    examples+=1
    print('Literal mixed-ring replays',examples)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--roots',type=Path,help='Primitive necklaces emitted by the corrected ledger replay.')
    verify(p.parse_args().roots)
