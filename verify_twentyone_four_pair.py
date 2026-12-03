"""Audit the odd 21-site branch with two disjoint straight four-site intervals."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from itertools import accumulate, permutations
from math import factorial
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_partial_adjacent_maxima import defect
from verify_tight_ring_small_deficits import physical
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_five9_and_triple7 import radius
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS
from verify_twentyone_two_runs import representatives

HERE=Path(__file__).resolve().parent
SEARCHES=HERE/'twentyone_four_pair_searches.tsv'


def orbit(placement):
    seen={placement};todo=[placement]
    while todo:
        x,s,y=todo.pop()
        for q in ((-x%21,-s%21,-y%21),(-x%21,(s+y-x)%21,-y%21),(y,-s%21,x)):
            if q not in seen:
                seen.add(q);todo.append(q)
    return seen


def counts(native=None):
    covered={};rows={}
    for line in (HERE/'twentyone_four_pair_counts.tsv').read_text().splitlines():
        d,s,e,m,all_odd,sparse,possible=map(int,line.split())
        key=(d,s,e);members=orbit(key)
        assert key==min(members) and len(members)==m and not members&covered.keys()
        assert all_odd==factorial(13)//2 and 0<=possible<=sparse<=all_odd
        rows[key]=(m,all_odd,sparse,possible)
        covered.update(dict.fromkeys(members,key))
    assert set(covered)=={(d,s,(d+t-s)%21) for d in range(21) for s in range(4,18) for t in range(4,18)}
    assert len(rows)==616
    if native:
        assert subprocess.check_output([native,'--control'],text=True).strip()=='Labeled placement controls 120'
        ordered=sorted(rows)
        args=''.join(' '.join(map(str,k))+'\n' for k in ordered)
        result=subprocess.run([native],input=args,capture_output=True,text=True,check=True)
        assert [tuple(map(int,line.split())) for line in result.stdout.splitlines()]==[
            (*k,*rows[k][1:]) for k in ordered]
    return rows


def population(rows,keys,index):
    # There are two ordered choices of the first four on each sparse labeled board.
    v=sum(21*rows[k][0]*rows[k][index] for k in keys)
    assert not v%2
    return v//2


def neighbor_counts(native=None):
    rows={}
    for line in (HERE/'twentyone_four_pair_neighbor_counts.tsv').read_text().splitlines():
        run,second,shapes,eligible,even,no_even,no_odd=map(int,line.split())
        key=run,second
        assert key not in rows and shapes==316 and even==20_661_255_014_400
        assert eligible==(24 if run==4 else 2 if second in (4,17) else 4)
        assert 0<no_even<even and 0<no_odd<even
        rows[key]=shapes,eligible,even,no_even,no_odd
    assert set(rows)=={(h,r) for h in (3,4) for r in range(4,18)}
    assert all(value==rows[h,21-r] for (h,r),value in rows.items())
    if native:
        proc=subprocess.run([native,'--four-four'],text=True,capture_output=True,check=True)
        fresh={}
        for line in proc.stdout.splitlines():
            fields=line.split()
            if fields[:2]!=['Sites','21']:continue
            assert fields[2:7]==['rank','intervals','4','and','4']
            assert fields[12:15]==['without','a','forced'] and fields[20:23]==['without','any','straight']
            run={'triple':3,'four':4}[fields[23]]
            key=run,int(fields[8])
            assert key not in fresh and fields[15]==fields[23]
            fresh[key]=tuple(int(fields[j]) for j in (11,16,19,25,27))
        assert fresh==rows
    return {h:(min(v[3] for (run,r),v in rows.items() if run==h),
               max(v[3] for (run,r),v in rows.items() if run==h)) for h in (3,4)}


def sharp_examples():
    rows={}
    for line in (HERE/'twentyone_four_pair_sharp_words.txt').read_text().splitlines():
        head,path=line.split('|');i,n,target=map(int,head.split())
        assert i not in rows and (n,target)==(21,37)
        rows[i]=list(map(int,path.split()))
    assert set(rows)==set(range(50))
    local=[p for p in permutations(range(6)) if all(i!=j for i,j in enumerate(p)) and defect(p)==3]
    assert len(local)==5
    k=0;seen=set()
    for tail in sorted(set(permutations((4,4,2,2,2)))):
        sites=[x+i for i,x in enumerate(accumulate((1,*tail)))]
        for order in local:
            relative=list(range(21))
            for i,j in enumerate(order):relative[sites[i]]=sites[j]
            board=[(x+10)%21 for x in relative]
            assert radius(board)==107 and len(rows[k])==37
            starts=[i for i in range(21) if board[i]!=(board[i-1]+1)%21]
            assert sorted((j-i)%21 for i,j in zip(starts,starts[1:]+starts[:1]))==[1]*7+[2]*3+[4]*2
            for sign in (-1,1):
                for origin in range(21):
                    p=[0]*21
                    for i,x in enumerate(board):p[(origin+sign*i)%21]=(origin+sign*x)%21
                    assert tuple(p) not in seen;seen.add(tuple(p))
                    path=[]
                    for g in rows[k]:
                        s=(origin+sign*(abs(g)-1)-(3 if sign<0 else 0))%21
                        path.append(sign*(1 if g>0 else -1)*(s+1))
                    physical(p,path)
            k+=1
    assert len(seen)==2100 and k==50
    print('Replayed 2,100 distinct sharp boards with exactly two fours, in 77,700 physical turns.')


def audit(searches,native=None):
    data=counts(native)
    candidates=set(representatives(37,4,4));assert len(candidates)==120
    assert (population(data,data,2),population(data,data,3))==(96_795_311_397_876,96_620_497_110_396)
    assert (population(data,candidates,2),population(data,candidates,3))==(16_658_079_083_541,16_629_268_174_218)
    receipts={}
    if searches:
        for line in searches.read_text().splitlines():
            d,s,e,raw,masks,nodes,term,opened=map(int,line.split())
            key=(d,s,e)
            assert key in candidates and key not in receipts and raw>=0 and masks>=0 and nodes>=term>=opened>=0
            receipts[key]=(raw,masks,nodes,term,opened)
    return data,candidates,receipts


def replay(rows,graphs,tables,workers):
    g=graphs.resolve()/'priority-projected37'
    assert (file_hash(g),file_hash(Path(str(g)+'.bin')))==GRAPH_DIGESTS[37]
    with TemporaryDirectory() as temp:
        root=Path(temp)
        exe,env=build_physical_search(tables,root,'verify_twentyone_two_runs.cpp')
        def execute(keys):
            request=''.join(' '.join(map(str,k))+'\n' for k in keys)
            p=subprocess.run([exe,'37',g,'4','4','--four-four-domains'],cwd=root,env=env,
                             input=request,text=True,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,check=True)
            records=[]
            for line in p.stdout.splitlines():
                if not line.startswith('Pair '):continue
                v=line.split()
                assert v[1]=='37' and v[5::2]==['raw','masks','visits','terminals','open']
                key=tuple(map(int,v[2:5]))
                assert tuple(map(int,v[6::2]))==rows[key]
                records.append(key)
            assert records==keys
        jobs=sorted(rows)
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(execute,[jobs[j::workers] for j in range(min(workers,len(jobs)))]))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--counter',type=Path)
    parser.add_argument('--neighbors',type=Path,help='Native executable for the signed one-turn census.')
    parser.add_argument('--searches',type=Path,default=SEARCHES)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    if bool(args.graphs)!=bool(args.tables) or args.workers<1 or (args.tables and not args.searches):
        parser.error('A native replay requires searches, graphs and tables, with a positive worker count.')
    data,possible,receipts=audit(args.searches,args.counter.resolve() if args.counter else None)
    if args.searches.resolve()==SEARCHES:
        assert receipts.keys()==possible and tuple(map(sum,zip(*receipts.values())))==(
            340_992_288_000,70_758,161_748_711,2_243,0)
    print('Even one-turn neighbors at fixed rank starts without a triple or a four:',
          neighbor_counts(args.neighbors.resolve() if args.neighbors else None))
    sharp_examples()
    closed={k for k,v in receipts.items() if not v[-1]}
    print('Complete zero-open placement receipts:',len(closed),'of',len(possible))
    print('Odd candidates after the run census and these receipts:',population(data,possible-closed,3))
    if args.tables:replay(receipts,args.graphs,args.tables,args.workers)
