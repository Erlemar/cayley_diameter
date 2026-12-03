"""Check the signed 21-site class with a straight four and two disjoint straight triples."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import accumulate, permutations
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_partial_adjacent_maxima import defect
from verify_tight_ring_small_deficits import physical
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_five9_and_triple7 import radius
from verify_twentyone_twelve_packets import GRAPH_DIGESTS, file_hash
from verify_twentyone_two_runs import three_placements

HERE=Path(__file__).resolve().parent
SEARCHES=HERE/'twentyone_four_three_three_searches.tsv'


def sharp():
    words={}
    for line in (HERE/'twentyone_four_three_three_sharp_words.txt').read_text().splitlines():
        head,letters=line.split('|')
        p=tuple(map(int,head.split()))
        w=tuple(map(int,letters.split()))
        assert p not in words and len(w)==37 and sorted(p)==list(range(21))
        words[p]=w
    orders=[p for p in permutations(range(6)) if all(i!=x for i,x in enumerate(p)) and defect(p)==3]
    assert len(orders)==5
    generated=set()
    seen=set()
    tally=Counter()
    for tail in sorted(set(permutations((3,3,2,2,1)))|set(permutations((3,3,3,1,1)))):
        sites=[x+i for i,x in enumerate(accumulate((4,*tail)))]
        for order in orders:
            v=list(range(21))
            for i,x in enumerate(order):
                v[sites[i]]=sites[x]
            p=tuple((x+10)%21 for x in v)
            assert p not in generated and radius(p)==107
            generated.add(p)
            starts=[i for i in range(21) if p[i]!=(p[i-1]+1)%21]
            runs=sorted((j-i)%21 for i,j in zip(starts,starts[1:]+starts[:1]))
            assert runs==sorted([1]*6+[4,*tail])
            for sign in (-1,1):
                for o in range(21):
                    board=[0]*21
                    for i,x in enumerate(p):
                        board[(o+sign*i)%21]=(o+sign*x)%21
                    assert tuple(board) not in seen
                    seen.add(tuple(board))
                    w=[]
                    for g in words[p]:
                        j=(o+sign*(abs(g)-1)-(3 if sign<0 else 0))%21
                        w.append(sign*(1 if g>0 else -1)*(j+1))
                    physical(board,w)
                    tally[runs.count(3)]+=1
    assert generated==words.keys() and tally=={2:6300,3:2100}
    print('Replayed 8,400 distinct exact-distance-37 boards in 310,800 turns.')


def census(native):
    run=subprocess.run([native],text=True,capture_output=True,check=True)
    lines=run.stdout.splitlines()
    assert 'One four and two disjoint triples even 79193313666642 odd 79193312188830' in lines
    assert 'Unique maximal four and at least two separate triples at twelve or more runs even 66656011019598 odd 66654908789931' in lines
    assert 'Unique maximal four without a separate triple at twelve or more runs even 66031617366556443 odd 66031614324295452' in lines
    assert 'Unique maximal four and exactly one separate triple at twelve or more runs even 3174250877076825 odd 3174254243865306' in lines


def receipts(path):
    raw,reps=three_placements((4,3,3),37)
    assert (raw,len(reps))==(28520,7236)
    data={}
    for line in path.read_text().splitlines():
        values=tuple(map(int,line.split()))
        assert len(values)==10
        key=values[:5]
        all_boards,masks,nodes,complete,unpriced=values[5:]
        assert key not in data and masks>=0 and all_boards>=masks and nodes>=complete>=unpriced>=0
        data[key]=values[5:]
    assert data.keys()<=set(reps)
    if path.resolve()==SEARCHES:
        assert data.keys()==set(reps) and all(row[-1]==0 for row in data.values())
        assert tuple(map(sum,zip(*data.values())))==(88459205760,730123,728891628,322,0)
    return data


def replay(data,graphs,tables,workers):
    g=graphs.resolve()/'priority-projected37'
    assert (file_hash(g),file_hash(Path(str(g)+'.bin')))==GRAPH_DIGESTS[37]
    with TemporaryDirectory() as temp:
        here=Path(temp)
        program,env=build_physical_search(tables,here,'verify_twentyone_two_runs.cpp')
        def worker(batch):
            inp=''.join(' '.join(map(str,key))+'\n' for key in batch)
            out=subprocess.run([program,'37',g,'4','3','3','--four-three-three-domains'],
                               input=inp,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,
                               env=env,cwd=here,text=True,check=True)
            got=[]
            for line in out.stdout.splitlines():
                if not line.startswith('Three '):
                    assert not line.startswith('OPEN ')
                    continue
                v=line.split()
                assert v[1]=='37' and v[7::2]==['raw','masks','visits','terminals','open']
                key=tuple(map(int,v[2:7]))
                assert tuple(map(int,v[8::2]))==data[key]
                got.append(key)
            assert got==batch
        keys=sorted(data)
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(worker,[keys[j::workers] for j in range(min(workers,len(keys)))]))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--searches',type=Path)
    p.add_argument('--counter',type=Path)
    p.add_argument('--graphs',type=Path)
    p.add_argument('--tables',type=Path)
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    if bool(args.graphs)!=bool(args.tables) or args.workers<1:
        p.error('Specify both tables and graphs for a physical replay, and a positive worker count.')
    sharp()
    if args.counter:
        census(args.counter.resolve())
    data=receipts(args.searches or SEARCHES)
    print('Physical placement receipts',len(data),'of 7,236. Totals',tuple(map(sum,zip(*data.values()))))
    if args.tables:
        replay(data,args.graphs,args.tables,args.workers)
