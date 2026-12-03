"""Verify uniform packet bounds for four through nine increasing runs."""
import argparse
from functools import lru_cache
from hashlib import sha256
from itertools import product
from mmap import ACCESS_READ,mmap
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_eight_alternating_runs import cost as rectangle_cost
from verify_local_interval import small_linear_distances,table_index
from verify_stable_rate import prices
from verify_twentyone_adjacent_layers import PROJECT,build
from wrapped4_runs import rectangle
from wrapped4_single_site import turn


@lru_cache(None)
def tables():
    return prices()


def norm(w):
    return w if w<2 else 2+(w-2)%3


def inversions(p):
    return sum(x>y for j,x in enumerate(p) for y in p[j+1:])


def trim(p):
    lo,hi=0,len(p)
    while lo<hi and p[lo]==lo: lo+=1
    while lo<hi and p[hi-1]==hi-1: hi-=1
    return lo,tuple(x-lo for x in p[lo:hi])


def padded(p,width,at):
    return tuple(range(at))+tuple(at+x for x in p)+tuple(range(at+len(p),width))


def physical_band(source,wanted,widths):
    positions={}
    board=[]
    for i in source:
        positions[i]=list(range(len(board),len(board)+widths[i]))
        board.extend(positions[i])
    active=source.copy()
    requests=[]
    samples=[]
    for i in wanted:
        depth=sum(widths[x] for x in active[:active.index(i)])
        requests.append((norm(widths[i]),norm(depth),source.index(i)))
        samples.extend((i,j,depth) for j in positions[i][:norm(widths[i])])
        active.remove(i)
    return requests,samples,positions,board


def reduced_batch(samples,earlier,total):
    # Read the literal positions. Suppress triples in each intervening blank gap.
    wanted=[j for _,j,_ in samples]
    local=[]
    blanks=0
    for site in range(total):
        if site in earlier: continue
        if site not in wanted:
            blanks+=1
        else:
            local.extend([None]*(blanks%3)); blanks=0
            local.append(wanted.index(site))
    new=len(wanted)
    for j,v in enumerate(local):
        if v is None: local[j]=new; new+=1
    return tuple(local)


def literal_plan(source,wanted,widths,mode,table):
    req,samples,positions,board=physical_band(source,wanted,widths)
    ids=[i for i,j,d in samples]
    costs={}
    for end in range(1,len(samples)+1):
        for start in range(max(0,end-7),end):
            part=samples[start:end]
            code=0
            for i,j,depth in part: code=3*code+depth%3
            value=tables()[len(part)][code]
            if ids[start]==ids[end-1]:
                value=min(value,rectangle_cost(end-start,part[0][2]))
            elif mode:
                q=reduced_batch(part,{j for _,j,_ in samples[:start]},len(board))
                area=inversions(q); _,p=trim(q)
                if len(p)<=9:
                    dist=small_linear_distances(9)
                    value=min(value,3*min(dist[bytes(padded(p,9,j))] for j in range(10-len(p)))-area)
                if mode==12 and len(p)<=12:
                    value=min(value,3*min(table[table_index(padded(p,12,j))] for j in range(13-len(p)))-area)
            costs[start,end]=value
    # Choose a literal location for the extra triples of every expandable run,
    # then partition each intervening list independently.
    starts={i:ids.index(i) for i in wanted}
    variable=[i for i in wanted if widths[i]>1]
    best=None
    for cuts in product(*(range(starts[i],starts[i]+norm(widths[i])+1) for i in variable)):
        dp={0:(0,[])}
        for end in range(1,len(samples)+1):
            stop=max((c for c in cuts if c<end),default=0)
            dp[end]=min((dp[start][0]+costs[start,end],dp[start][1]+[(start,end)])
                        for start in range(max(stop,end-7),end))
        score,parts=dp[len(samples)]
        if best is None or score<best[0]: best=(score,parts,dict(zip(variable,cuts)))
    return req,best,costs


def short_word(p,table):
    # Recover a word directly from the twelve-site distances by descending one edge.
    initial=list(p)
    remaining=table[table_index(initial)]
    word=[]
    while remaining:
        for i,sign in product(range(9),(-1,1)):
            after=initial.copy(); turn(after,i,4,sign)
            if table[table_index(after)]==remaining-1:
                initial=after; remaining-=1; word.append(sign*(i+1)); break
        else: raise AssertionError('no descending edge in the line table')
    assert initial==list(range(12))
    return word


def concrete(source,wanted,widths,plan,costs,table):
    _,samples,positions,board=physical_band(source,wanted,widths)
    score,parts,cuts=plan
    literal=[]; insertions={}
    for i in wanted:
        length=norm(widths[i]); cut=cuts.get(i,len(literal))-len(literal)
        extra=widths[i]-length
        assert 0<=cut<=length and extra%3==0
        if extra: insertions.setdefault(len(literal)+cut,[]).append(positions[i][cut:cut+extra])
        literal.extend(positions[i][:cut]+positions[i][cut+extra:])
    goal=[j for i in wanted for j in positions[i]]+[j for j in board if all(j not in positions[i] for i in wanted)]
    area=inversions(goal); moves=settled=0; n=len(board)
    def apply(word):
        nonlocal moves
        for mv in word:
            turn(board,(abs(mv)-1)%n,4,1 if mv>0 else -1); moves+=1
    def block(labels):
        first=board.index(labels[0]); assert board[first:first+len(labels)]==labels
        apply(rectangle(first-settled,len(labels),settled) if first>settled else [])
    for low,high in [*parts,(len(literal),len(literal))]:
        for labels in insertions.get(low,[]):
            block(labels); settled+=len(labels)
        if low==high: continue
        labels=literal[low:high]
        start_moves=moves
        charge=sum(depth for _,_,depth in samples[low:high])
        if samples[low][0]==samples[high-1][0] and rectangle_cost(len(labels),samples[low][2])<=costs[low,high]:
            block(labels)
        else:
            right=n
            while True:
                while right>settled and board[right-1] not in labels: right-=1
                j=next((i for i in range(settled,right-2) if all(v not in labels for v in board[i:i+3])),None)
                if j is None: break
                for i in range(j+3,right):
                    if board[i] in labels: apply([-(i-2)])
                right-=3
            active=board[settled:right]
            target=labels+[x for x in active if x not in labels]
            q=tuple(target.index(x) for x in active)
            shift,p=trim(q)
            assert len(p)<=12
            length,pad=min((table[table_index(padded(p,12,l))],l) for l in range(13-len(p)))
            word=short_word(padded(p,12,pad),table)
            assert len(word)==length
            offset=settled+shift-pad
            apply([(1 if m>0 else -1)*(1+(abs(m)-1+offset)%n) for m in word])
        assert board[settled:settled+len(labels)]==labels
        settled+=len(labels)
        assert 3*(moves-start_moves)<=charge+costs[low,high]
    assert board==goal and 3*moves<=area+score
    return moves


def controls(program,mode,table_path,table):
    rng=Random(702)
    rows=[]; expected=[]; moves=0
    for index in range(210):
        k=rng.randint(3,7)
        source=list(range(k)); rng.shuffle(source)
        wanted=rng.sample(range(k),rng.randint(1,min(3,k-1)))
        widths=[rng.randint(1,16) for _ in source]
        while sum(norm(widths[i]) for i in wanted)>6:
            widths[rng.choice(wanted)]=1
        if sum(widths)<12: widths[next(i for i in source if i not in wanted)]+=12
        req,plan,costs=literal_plan(source,wanted,widths,mode,table)
        rows.append(' '.join(map(str,[len(req),*(x for token in req for x in token)])))
        expected.append(plan[0])
        if table is not None: moves+=concrete(source,wanted,widths,plan,costs,table)
    args=[str(program),str(mode),*([str(table_path)] if mode==12 else []),'--bands']
    actual=list(map(int,subprocess.check_output(args,input='\n'.join(rows)+'\n',text=True,cwd=PROJECT).split()))
    assert actual==expected
    if table is not None: assert moves=={0:10478,9:10448,12:10448}[mode]
    print('Expanded bands',len(rows),'physical turns',moves,'local width',mode,flush=True)


def check_census(output,mode):
    expected=[
        ([14,20,14,12],[14,20,14,12]),
        ([16,20,20,24,20],[16,20,20,24,20]),
        ([18,24,30,28,24,20],[18,24,30,28,24,20]),
        ([22,26,30,34,34,24,22],[22,26,30,34,32,24,22]),
        ([26,28,34,40,38,38,26,20],[26,28,34,40,38,38,26,20]),
    ]
    if mode==0:
        expected[1]=([16,20,22,24,20],[16,20,22,24,20])
        expected[4]=([26,32,34,40,40,38,26,24],[26,32,34,40,40,38,26,24])
    lines=output.splitlines()
    assert len(lines)==15
    for j,((orders,colours),rows) in enumerate(zip(((1,2),(8,15),(36,116),(229,1128),(1625,13282)),expected)):
        header=lines[3*j].split()
        assert tuple(int(header[i]) for i in (0,2,4))==(j+4,orders,colours)
        for side in (0,1):
            actual=list(map(int,lines[3*j+1+side].split()[2:]))
            assert actual==rows[side],(mode,j+4,side,actual,rows[side])


def nine_run_census(program,workers,refined=False,two_ended=False):
    from concurrent.futures import ThreadPoolExecutor
    from itertools import permutations
    from math import comb,factorial
    k=8
    admissible=sum((-1)**j*comb(k+1,j)*factorial(k-j) for j in range(k+1))+(-1)**(k+1)
    assert admissible==13208
    colourings=0
    for target in permutations(range(k)):
        if not target[0] or target[-1]==k-1 or any(b==a+1 for a,b in zip(target,target[1:])):
            continue
        free=0
        for j,t in enumerate(target):
            source_prefix=set(range(t));target_prefix=set(target[:j])
            free+=source_prefix==target_prefix or bool(source_prefix-target_prefix and target_prefix-source_prefix)
        colourings+=2**free
    def part(i):
        option='36' if two_ended else '--nine-widths' if refined else '--nine-runs'
        lines=subprocess.check_output([str(program),option,str(i),'8'],text=True,cwd=PROJECT).splitlines()
        header=lines[0].split()
        assert len(lines)==3+int(two_ended) and (int(header[0]),int(header[2]))==(9,admissible)
        counts=tuple(int(lines[3].split()[j]) for j in (2,7)) if two_ended else ()
        return int(header[4]),[list(map(int,line.split()[2:])) for line in lines[1:3]],counts
    with ThreadPoolExecutor(workers) as pool: parts=list(pool.map(part,range(8)))
    assert sum(n for n,_,_ in parts)==colourings==182746
    bounds=[[max(row[side][s] for _,row,_ in parts) for s in range(k+1)] for side in range(2)]
    expected=([[36,36,36,36,38,42,36,36,36]]*2 if two_ended else
              [[28,32,36,42,44,44,38,30,24],[28,32,36,40,44,42,38,30,24]] if refined else
              [[40,40,40,42,44,44,40,40,40]]*2)
    assert bounds==expected
    if two_ended:
        counts=tuple(map(sum,zip(*(values for _,_,values in parts))))
        assert counts==(1920,1915)
        print('Two-ended comparisons and closures at the current threshold',*counts,flush=True)
    print('Nine runs, orders',admissible,'colourings',colourings,'any and singleton donor bounds',*bounds,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables',type=Path,help='also recover physical words from the twelve-site distance table')
    parser.add_argument('--nine-runs',action='store_true',help='enumerate the nine-run target orders')
    parser.add_argument('--nine-widths',action='store_true',help='sharpen the nine-run singleton columns with the nine-site table')
    parser.add_argument('--nine-two-ended',action='store_true',help='use common cuts and two-ended sorts for the nine-run census')
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    if args.workers<1: parser.error('Expected a positive worker count.')
    table_path=(args.tables/'w4_packet_radius_0.bin').resolve() if args.tables else None
    assert sha256((PROJECT/'stable_residue_bounds.txt').read_bytes()).hexdigest()=='3d3fd4e4644c12bc4d3402130a5c22fd7eee8546c409236a23aa09666e304f79'
    if table_path:
        with table_path.open('rb') as f:
            table=mmap(f.fileno(),0,access=ACCESS_READ)
        assert sha256(table).hexdigest()=='846153dea0580f0c4f3f011a0d67a366e3a0af015542415fd690d4937f0a9799'
    else: table=None
    with TemporaryDirectory() as tmp:
        program=Path(tmp)/'packet-cutoffs'
        build(PROJECT/'verify_run_packet_cutoffs.cpp',program)
        if args.nine_two_ended:
            from verify_nine_high_defects import physical_controls
            uniform=Path(tmp)/'uniform-ends'
            build(PROJECT/'verify_nine_uniform_ends.cpp',uniform)
            physical_controls(uniform)
            nine_run_census(uniform,args.workers,True,True)
            if table is not None: table.close()
            return
        if args.nine_runs or args.nine_widths:
            controls(program,9 if args.nine_widths else 0,None,table)
            nine_run_census(program,args.workers,args.nine_widths)
            if table is not None: table.close()
            return
        for mode in ((0,9,12) if table_path else (0,9)):
            controls(program,mode,table_path,table)
            args=[str(program),str(mode),*([str(table_path)] if mode==12 else [])]
            output=subprocess.check_output(args,text=True,cwd=PROJECT)
            check_census(output,mode)
            print(output,flush=True)
    if table is not None: table.close()


if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions.')
    main()
