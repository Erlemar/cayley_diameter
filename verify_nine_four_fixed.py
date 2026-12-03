"""Verify the diameter bound for nine runs with four fixed runs at a canonical rotation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import gzip
from hashlib import sha256
from mmap import ACCESS_READ,mmap
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_eight_gap_diameter import check_arbitrary_cuts,literal_small
from verify_eight_packet_endpoints import seeds,verify_paired_word
from verify_five_run_steps import replay
from verify_local_interval import small_linear_distances,table_index
from verify_run_packet_cutoffs import inversions,literal_plan,padded,short_word
from verify_twentyone_adjacent_layers import PROJECT,build


def relative(source,target,width):
    starts={};at=0
    for x in target:starts[x]=at;at+=width[x]
    return tuple(starts[x]+j for x in source for j in range(width[x]))


def route_controls(program,table):
    rng=Random(711);rows=[];independent=[];original=[]
    for i in range(48):
        k=rng.randrange(3,6);source=list(range(k));target=source.copy();rng.shuffle(source);rng.shuffle(target)
        width=[1]*k
        for _ in range(rng.randrange(0,10-k)):width[rng.randrange(k)]+=1
        base=[v if v<=1 else 2+(v-2)%3 for v in width]
        variable=sum(1<<j for j,v in enumerate(base) if v>1)
        rows.append(' '.join(map(str,[k,variable,*base,*source,*target])))
        def literal_plan_for_band(seq,requested):
            return literal_plan(list(seq),list(requested),width,9,table)[1][0]
        @lru_cache(None)
        def route(active):
            src=tuple(i for i in source if i in active);dst=tuple(i for i in target if i in active)
            if src==dst:return 0
            best=10000
            if not any(variable&(1<<j) for j in active):
                perm=relative(src,dst,width)
                dist=small_linear_distances(9)
                best=3*min(dist[bytes(padded(perm,9,j))] for j in range(10-len(perm)))-inversions(perm)
            for a,b in ((src,dst),(dst,src),(src[::-1],dst[::-1]),(dst[::-1],src[::-1])):
                for length in range(1,min(3,len(b))+1):
                    group=b[:length]
                    best=min(best,literal_plan_for_band(a,group)+route(active-frozenset(group)))
            return best
        independent.append(route(frozenset(source)))
        original.append(relative(source,target,width))
    result=subprocess.check_output([program,'--ends'],input='\n'.join(rows)+'\n',text=True,cwd=PROJECT)
    values=list(map(int,result.split()));assert len(values)==len(rows)
    moves=0
    for score,minimum,perm in zip(values,independent,original):
        assert score>=minimum,(perm,score,minimum)
        if table is None:continue
        distance,offset=min((table[table_index(padded(perm,12,j))],j) for j in range(13-len(perm)))
        assert 3*distance<=inversions(perm)+score,(perm,score,distance)
        board=padded(perm,12,offset);word=short_word(board,table)
        replay(list(board),word);moves+=len(word)
    print('Independent two-ended routes',len(values),'physical twelve-site turns',moves,flush=True)


def verify(work,workers,table):
    cores=work/'cores';packet=work/'packet';ends=work/'compatible';source=work/'orders'
    for name,exe in (('verify_seven_long_runs.cpp',cores),('verify_eight_multiple_gaps.cpp',packet),
                     ('verify_nine_compatible_routes.cpp',ends)):build(PROJECT/name,exe)
    route_controls(ends,table)
    with source.open('w') as file:subprocess.run([cores,'--nine-four-gaps'],stdout=file,check=True)
    small=set();samples=[];lines=source.read_text().splitlines();assert len(lines)==15960
    for j,row in enumerate(lines):
        f,q,m,*tail=map(int,row.split());assert f==4
        p=tuple(tail[:m]);cuts=tuple(tail[m:])
        if m<=8:small.add((q,p,cuts))
        if j%521==0:samples.append((p,cuts))
    assert small==literal_small(4,runs=9,low=6,high=43)
    check_arbitrary_cuts(samples,4)
    def run(shard):
        remainder=work/f'ordinary-{shard}';endpoints=work/f'ends-{shard}'
        fields=subprocess.check_output([packet,source,remainder,str(shard)],text=True,cwd=PROJECT).split()
        counts=tuple(int(fields[i]) for i in (1,3,7,9,12,14));assert counts[:2]==(15960,4110)
        with remainder.open('r') as inp,endpoints.open('w') as out:
            result=subprocess.run([ends],stdin=inp,stdout=out,stderr=subprocess.PIPE,text=True,check=True,cwd=PROJECT)
        log=result.stderr.split();more=tuple(int(log[i]) for i in (3,5,7,9));assert more[0]==counts[-1]
        return counts[2:],more,endpoints.read_text().splitlines()
    with ThreadPoolExecutor(workers) as pool:parts=list(pool.map(run,range(4)))
    counts=tuple(map(sum,zip(*(v for v,_,_ in parts))));more=tuple(map(sum,zip(*(v for _,v,_ in parts))))
    assert counts==(44519520,3197869,41315178,6473) and more==(6473,6147,0,326)
    cases=sorted({key for _,_,rows in parts for row in rows for key in seeds(row,True)})
    bank=PROJECT/'nine_four_fixed_gap_words.txt.gz'
    assert len(cases)==541 and sha256(bank.read_bytes()).hexdigest()=='b3dd3db9b368dc01472056f691f2048bf6545139baf5fff915a381b780245107'
    turns=grown=0
    with gzip.open(bank,'rt') as file:
        for i,key in enumerate(cases):
            j,k,*word=map(int,next(file).split());assert j==i and len(word)==k
            grown+=verify_paired_word(*key,word);turns+=k
        assert not file.readline()
    assert (turns,grown)==(35069,98568)
    print('Four fixed runs, quota assignments',counts[0],'endpoint profiles',more[-1],'seeds',len(cases),
          'seed turns',turns,'enlarged turns',grown,flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--tables',type=Path,help='replay the independent physical controls from the twelve-site line table')
    args=parser.parse_args()
    if args.workers<1:parser.error('Expected a positive worker count.')
    with TemporaryDirectory() as tmp:
        if args.tables:
            with (args.tables/'w4_packet_radius_0.bin').open('rb') as file,mmap(file.fileno(),0,access=ACCESS_READ) as table:
                assert sha256(table).hexdigest()=='846153dea0580f0c4f3f011a0d67a366e3a0af015542415fd690d4937f0a9799'
                verify(Path(tmp),args.workers,table)
        else:verify(Path(tmp),args.workers,None)
