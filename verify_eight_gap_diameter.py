"""Prove the eight-run bound for the indicated number of fixed gaps at a canonical rotation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import combinations,permutations
import gzip
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_eight_alternating_runs import cost,physical
from verify_eight_four_cycle_growth import verify_multiple_word
from verify_eight_packet_endpoints import seeds
from verify_twentyone_adjacent_layers import PROJECT,build
from wrapped4_runs import gather

SINGLE_CORES=(1289,96168,1845437,5496959,1912886,318899,4215,0)
SINGLE_LITERAL=(4926,380968,7357160,21936220,7632266,1269902,16770,0)
SINGLE_SUPPORT=(20,24,31,38,36,36,24,0)
SINGLE_FAMILIES=(24831,2357562,60992003,231119542,83002035,15258078,158374,0)


def literal_small(fixed,runs=8,low=8,high=35):
    found=set()
    for m in range(2,9):
        for p in permutations(range(m)):
            if any(i==v for i,v in enumerate(p)): continue
            q=sum(abs(i-v) for i,v in enumerate(p))-sum(x>y for i,x in enumerate(p) for y in p[i+1:])
            if not low<=q<=high: continue
            for cuts in combinations(range(1,m),fixed-1):
                full=(*cuts,m)
                occupied=[]; board=[]
                for i in range(m):
                    occupied.append(len(board));board.append(len(board))
                    if i+1 in full: board.append(len(board))
                for i,v in enumerate(p):board[occupied[i]]=occupied[v]
                if sum(board[(i+1)%len(board)]!=(v+1)%len(board) for i,v in enumerate(board))==runs:
                    found.add((q,p,full))
    return found


def check_arbitrary_cuts(samples,fixed):
    rng=Random(704+fixed);turns=checks=0
    for case,(p,cuts) in enumerate(samples):
        m=len(p);g=[rng.randint(1,10) for _ in cuts]
        c=rng.randint(0,g[-1]); selected=[bool(rng.randrange(2)) for _ in g[:-1]]
        quota=sum(v for v,take in zip(g,selected) if take)+c
        b=sum(i<v for i,v in enumerate(p))+quota
        points=[];is_chosen=[];j=0
        for i,v in enumerate(p):
            points.append(len(is_chosen));is_chosen.append(v>i)
            if i+1 in cuts:
                if j==len(g)-1: is_chosen.extend([True]*c+[False]*(g[j]-c))
                else: is_chosen.extend([selected[j]]*g[j])
                j+=1
        n=len(is_chosen); images=list(range(n))
        for i,v in enumerate(p):images[points[i]]=points[v]
        q=sum(abs(i-v) for i,v in enumerate(p))-sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        for seam in range(n):
            rel=[(images[(i+seam)%n]-seam)%n for i in range(n)]
            colors=[x>i if x!=i else is_chosen[(i+seam)%n] for i,x in enumerate(rel)]
            assert sum(colors)==b
            starts=[0]+[i for i in range(1,n) if rel[i]!=rel[i-1]+1 or colors[i]!=colors[i-1]]
            widths={s:t-s for s,t in zip(starts,starts[1:]+[n])}
            target=sorted(starts,key=rel.__getitem__)
            one=gather(starts,[i for i in target if colors[i]],widths)
            two=gather(target,[i for i in starts if not colors[i]],widths)
            assert sum(x*y for _,x,y in one+two)==b*(n-b)-q
            if seam==(case*7)%n:
                charge=sum(cost(x,y) for _,x,y in one+two)
                turns+=physical((starts,target,widths,n,b,one,two),charge)
            checks+=1
    print('Physical checks of arbitrary moving-site and split-donor cuts',checks,'turns',turns,flush=True)


def single(work,workers):
    program=work/'one-gap'
    build(PROJECT/'verify_eight_one_gap.cpp',program)
    def check(s):
        residual=work/f'open-{s}'
        text=subprocess.check_output([str(program),str(s),str(residual)],text=True,cwd=PROJECT)
        fields=text.split();nums=tuple(int(fields[i]) for i in (2,5,8,11,14,17,19))
        assert nums[:4]==(s,SINGLE_LITERAL[s],SINGLE_CORES[s],SINGLE_SUPPORT[s])
        assert nums[4]==nums[5] and nums[6]==0 and residual.stat().st_size==0
        assert nums[4]==SINGLE_FAMILIES[s]
        print(text.rstrip(),flush=True)
        return nums[4]
    with ThreadPoolExecutor(workers) as pool:totals=list(pool.map(check,range(8)))
    assert sum(totals)==392912425
    print('Full one-gap quota families',sum(totals),flush=True)


def replay_endpoints(fixed,profiles):
    cases=sorted({key for row in profiles for key in seeds(row)})
    bank=PROJECT/f'eight_{fixed}_fixed_gap_packet_words.txt.gz'
    expected={2:(167,'178f5aa64b5f81c6daaa0b3cc5c53236c6f925b7695696abe9b016cef99b84cd'),
              3:(273,'a04f6f034462e36742473b86857ca2eae58159ed6f0a49c8c97e21d8043fd378')}
    assert (len(cases),sha256(bank.read_bytes()).hexdigest())==expected[fixed]
    seed_turns=grown_turns=0
    with gzip.open(bank,'rt') as file:
        for index,(p,g,b,marks) in enumerate(cases):
            i,n,*word=map(int,next(file).split())
            assert i==index and n==len(word)
            seed_turns+=n
            grown_turns+=verify_multiple_word(p,(1,)*len(p),g,b,marks,word)
        assert not file.readline()
    assert (seed_turns,grown_turns)=={2:(8419,23873),3:(19080,56813)}[fixed]
    print('Endpoint seeds',len(cases),'seed and enlarged physical turns',seed_turns,grown_turns,flush=True)


def multiple(work,fixed,workers):
    generator=work/'cores';program=work/'multiple-gaps';source=work/'shapes'
    build(PROJECT/'verify_seven_long_runs.cpp',generator)
    build(PROJECT/'verify_eight_multiple_gaps.cpp',program)
    with source.open('w') as file:
        subprocess.run([str(generator),'--eight-gaps',str(fixed)],stdout=file,check=True)
    small=set();samples=[];rng=Random(704+fixed);count=0
    with source.open('rb') as file:
        for count,line in enumerate(file,1):
            head=line.split(maxsplit=3)
            m=int(head[2]);take=rng.randrange(count)
            if m>8 and take>=32: continue
            f,q,m,*v=map(int,line.split()); p=tuple(v[:m]);cuts=tuple(v[m:])
            assert f==fixed
            if m<=8:small.add((q,p,cuts))
            if len(samples)<32:samples.append((p,cuts))
            elif take<32:samples[take]=(p,cuts)
    assert small==literal_small(fixed)
    check_arbitrary_cuts(samples,fixed)
    def run(shard):
        output=work/f'exceptions-{shard}'
        log=subprocess.check_output([str(program),str(source),str(output),str(shard)],text=True,cwd=PROJECT)
        v=log.split();assert int(v[1])==count and int(v[5])==shard
        numbers=tuple(int(v[i]) for i in (3,7,9,12,14))
        rows=output.read_text().splitlines()
        assert len(rows)==numbers[4] and numbers[1]==sum(numbers[2:])
        print(log.rstrip(),flush=True)
        return numbers,rows
    shards=range(4) if workers>1 else (-1,)
    with ThreadPoolExecutor(workers) as pool:parts=list(pool.map(run,shards))
    counts=tuple(map(sum,zip(*(v[1:] for v,_ in parts))))
    canonical=parts[0][0][0];assert all(v[0]==canonical for v,_ in parts)
    expected={2:(8176309,2046799,360236624,173971894,186264582,148),
              3:(114270,29853,40838904,15558893,25279852,159)}
    assert (count,canonical,*counts)==expected[fixed]
    rows=[row for _,lines in parts for row in lines]
    assert len(set(rows))==len(rows)
    replay_endpoints(fixed,rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixed',type=int,choices=(1,2,3))
    parser.add_argument('--workers',type=int,default=1)
    args=parser.parse_args()
    if args.workers<1:parser.error('Expected a positive worker count.')
    with TemporaryDirectory() as temp:
        work=Path(temp)
        if args.fixed==1: single(work,args.workers)
        else: multiple(work,args.fixed,args.workers)


if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions.')
    main()
