"""Verify the physical diameter bound on the corrected round-one twelve-letter graph."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from itertools import combinations_with_replacement
import lzma
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_binary_bound import machines, scalar, signed_cap
from verify_tight_ring_complete import excess, get_profiles, parse
from verify_tight_ring_critical_tiles import CRITICAL, Chart, base_charts, cyclic
from verify_tight_ring_small_deficits import HERE, PURE, board, chart_word, cut_order, physical
from verify_triple_tiles import turn
from verify_twentyone_tight_rings import build, digest
from wrapped4_binary_excess import binary_bound


FILES = {
    'c12-rebuilt.txt': 'e783d1ac91cd569ec2c1e4004bfe8c9490514c0db2bec733e524f5b63b60d315',
    'mean.txt': '00b91dfb4365619808935ef0efd631dae5a0f2220681a5981cb2dee0846223c0',
    'stability.txt': 'f6bb3a6a4f1e2d771805ffd92e8f91e4298eae707b22b81ada542cbde9da7feb',
    'binary.txt': '0d169c0d92585f26a195f078094ef9c1c5b88ea18fb59261df258f00ba88dc00',
    'facets.bin': '4911189325c68cc230ef65927c21acc395080f899ca7eeeabce4f7aa1a129994',
}
SHARP = '001131241312413113131012554'
ROOT = '12413124131'
LARGE_RETURNS = (
    (6, 17628, 213, 17568, 39276, 66132, 0),
    (7, 270131, 133, 90507, 385545, 157497, 0),
    (8, 4220003, 98, 83023, 462978, 35160, 0),
    (9, 88568114, 45, 79, 474, 0, 0),
)
# Deficit maps to first and last surviving population a, cell count, largest n.
LAYERS = {2:(16,16,10,30), 3:(17,25,101,47), 4:(17,33,191,62),
          5:(18,41,213,77), 6:(18,50,248,94), 7:(19,51,133,95), 8:(19,47,53,86)}
FACETS = ((1,5,6), (10,11,53), (5,4,27), (2,1,13))
FIRST = HERE/'tight_ring_round_one_returns.tsv'
OUTSIDE = HERE/'tight_ring_round_one_outside.tsv'


def finite_ranges():
    scalar()
    table=get_profiles()
    for e in range(1,10):
        cells=[]
        for a in range(e+1,25*e//3+1):
            b=a-e
            n=a+b
            if n<=29 or a<=14:
                continue
            for h in range(a,2*a+1):
                if any(p*a+q*(2*n-3*h)>k*e for p,q,k in FACETS):
                    continue
                if not signed_cap(a*b-h,excess(table,a,b,h),n):
                    cells.append((a,n))
        if cells:
            assert (min(a for a,n in cells),max(a for a,n in cells),len(cells),
                    max(n for a,n in cells))==LAYERS[e]
        else:
            assert e not in LAYERS
    assert digest(OUTSIDE)=='5d7ec8344111132f0862b2b64394ba47ee579ebdb5f7fa8856e42f2387697313'
    rows,opens=parse(OUTSIDE.read_text().splitlines())
    assert set(rows)=={(e,a) for e,(lo,hi,_,_) in LAYERS.items() for a in range(lo,hi+1)}
    assert not opens and tuple(map(sum,zip(*rows.values())))==(57147,394840,0,0)
    for e,total,loss,kept,first,second,unpriced in LARGE_RETURNS:
        losses=[6*e-a-5*(2*(2*a-e)-3*h)
                for a in range(e+1,25*e//3+30) for h in range(a,2*a+1)
                if not signed_cap(a*(a-e)-h,2*binary_bound(a,a-e),2*a-e)]
        assert max(losses)==loss and kept<=total and first+second==6*kept and unpriced==0
    assert sum(row[1] for row in LARGE_RETURNS)==93075876
    print('Outside numeric cells, population layers, evaluated necklaces',
          sum(x[2] for x in LAYERS.values()),len(rows),sum(sum(x) for x in rows.values()),flush=True)


def seed_words():
    assert digest(FIRST)=='34b883ba768a8bc1685e13d01d82668485d51f770c3262f52e9ef8a5b423cf7b'
    wanted={}
    counts=Counter()
    for line in FIRST.read_text().splitlines():
        tag,i,j,e,w=line.split()
        j,e=int(j),int(e)
        assert tag=='Return' and i=='0' and w[0]=='1' and 0<=j<5
        base=w+(PURE[j:] if j else '')
        assert base.endswith(ROOT) and len(base)-sum(int(d)%3 for d in base)==e
        counts[e]+=1
        for t in range(6):
            word=base+PURE*t
            assert word not in wanted
            wanted[word]=e
    assert counts=={3:7,4:43,5:561}
    return wanted


def replay_seeds():
    wanted=seed_words()
    inputs=('tight_ring_deficit_three_words.txt.gz','tight_ring_excursion_seed_words.txt.gz',
            'tight_ring_round_one_seeds.txt.gz')
    assert digest(HERE/inputs[-1])=='97275b0e333075ea61713f40b24c95327428c6895b7f505e5cc41a5f4ff44d1e'
    nwords=Counter()
    charges=defaultdict(list)
    prices=Counter()
    for name in inputs:
        with gzip.open(HERE/name,'rt') as source:
            for row in source:
                header,*parts=row.split('|')
                tokens=header.split()
                if tokens[0]=='physical':
                    continue
                w,cut=tokens[-2:]
                if w not in wanted:
                    continue
                e=wanted.pop(w)
                cut=int(cut)
                right,b,p,rel=board(w)
                a,n=len(right),len(p)
                assert (n,a-b,cut)==(2*a-e,e,(right[-1]+1)%n)
                front,back=[list(map(int,field.split())) for field in parts]
                assert all(1<=abs(g)<=n-3 for part in (front,back) for g in part)
                u=cut_order(rel,cut)
                for g in front:
                    turn(u,g)
                u=u[b:]+u[:b]
                for g in back:
                    turn(u,g)
                assert u==list(range(n))
                moves=chart_word(cut,Chart(n,b,front,back),n)
                physical(p,moves)
                prices[e]+=len(moves)
                nwords[name]+=1
                charges[e].append(3*len(moves)-a*b)
    assert not wanted and list(nwords.values())==[36,3276,354]
    maxima={e:max(v) for e,v in charges.items()}
    assert maxima=={3:-3,4:0,5:3}
    neutral=base_charts()[6]
    assert 3*(len(neutral.front)+len(neutral.back))-30*30==-12
    for k in (2,3):
        for parts in combinations_with_replacement(range(3,10),k):
            e=sum(parts)
            if e<=9:
                assert sum(maxima.get(j,j*j//4+4) for j in parts)+8*(k-1)<=e*e//4+4
    print('Replayed 3666 ordinary charts and labeled words. Deficit, charts, turns, maximum 3J-ab',
          [(e,len(charges[e]),prices[e],maxima[e]) for e in sorted(charges)],flush=True)


def checked_process(command):
    return subprocess.run(command,check=True,stdout=subprocess.PIPE,text=True).stdout


def native(inputs,work,workers):
    for name,expected in FILES.items():
        dest=work/name
        with lzma.open(inputs/(name+'.xz'),'rb') as src,dest.open('wb') as out:
            shutil.copyfileobj(src,out)
        assert digest(dest)==expected,name
    graph,mean,stable,binary,facets=(work/name for name in FILES)
    marked={cyclic(SHARP,i,12).encode() for i in range(len(SHARP))}
    assert len(marked)==27 and len(marked-{w.encode() for w in CRITICAL})==25
    assert len(SHARP)-sum(int(x)%3 for x in SHARP)==3
    absent={cyclic('13241',i,12).encode() for i in range(5)}
    with graph.open('rb') as source:
        for line in source:
            w=line.rstrip()
            assert w not in absent
            marked.discard(w)
    assert not marked
    machines(work)
    profiles=work/'profiles.txt'
    tools={s:build('verify_tight_ring_'+s,work)
           for s in ('binary_profiles','small_deficits','excursion_lengths','return_dp','outside_binary')}
    with profiles.open('w') as out:
        subprocess.run([tools['binary_profiles'],work,'75'],stdout=out,check=True)
    get_profiles(profiles)
    small=checked_process([tools['small_deficits'],graph,mean,stable,'--returns','5','--round-one'])
    assert small.splitlines()==FIRST.read_text().splitlines()
    lengths=checked_process([tools['excursion_lengths'],graph,mean,'--round-one']).splitlines()
    expected=[[17,17,18,17,19]]+[[-1]*5 for _ in range(7)]+[[21,23,-1,25,-1],[23,25,22,28,-1],[36,39,24,30,20]]
    assert lengths==[' '.join(map(str,[('Shortest' if i<5 else 'Longest'),i if i<5 else i-5,*row]))
                     for i,row in enumerate(expected)]
    lines=checked_process([tools['return_dp'],graph,mean,binary,work,'--round-one']).splitlines()
    assert lines==['Returns '+' '.join(map(str,row)) for row in LARGE_RETURNS]
    print('Confirmed every first-return count and price, including 93,075,876 at deficits 6 through 9.',flush=True)
    def layer(e):
        lo,hi,_,_=LAYERS[e]
        result=checked_process([tools['outside_binary'],graph,mean,stable,binary,work,
                                str(e),str(lo),str(hi),'--savings','--facets',facets,
                                '--closing','--profiles',profiles,'--round-one'])
        print('Confirmed outside search at deficit',e,flush=True)
        return result.splitlines()
    with ThreadPoolExecutor(workers) as pool:
        lines=[line for batch in pool.map(layer,sorted(LAYERS)) for line in batch]
    assert parse(lines)==parse(OUTSIDE.read_text().splitlines())
    print('All 7,960,559 edges and every finite layer of the corrected round-one graph checked.',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--graph-inputs',type=Path,help='Directory containing the five compressed certificate files')
    ap.add_argument('--workers',type=int,default=1,help='Concurrent outside searches (each needs about 2 GB)')
    args=ap.parse_args()
    if args.workers<1:
        ap.error('--workers must be positive')
    finite_ranges()
    replay_seeds()
    if args.graph_inputs:
        with TemporaryDirectory() as temp:
            native(args.graph_inputs,Path(temp),args.workers)
