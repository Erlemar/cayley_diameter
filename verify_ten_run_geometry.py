"""Reproduce the ten-run sorting certificates at the stated adjacent deficits and singleton counts."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_ten_run_ceiling import singleton_shards
from verify_eight_packet_endpoints import seeds, verify_paired_word
from verify_twentyone_adjacent_layers import PROJECT, build


def high_types():
    # The rows are excess, red color mask, red/blue donor quotas, widths, target order.
    a=(2,4,3,5,7,6,8,1,0)
    b=(2,1,3,5,4,6,8,7,0)
    first={(40,3,0,1,1,1,x,1,1,y,1,1,z,*a) for x,y,z in product(range(2,5),repeat=3)}
    second={(42,1,0,3,3,1,1,x,1,1,y,1,1,*b) for x,y in product(range(2,5),repeat=2)}
    return first|second


def jobs_at_32():
    return [(i,64,j,j) for i,(_,any_donor,_,_) in enumerate(singleton_shards())
            for j,price in enumerate(any_donor) if price>32]


def check_endpoints(lines,bank):
    points=set()
    all_unit=0
    for text in lines:
        fields=text.split()
        assert fields.pop(0)=='Open'
        fixed,q,m=map(int,fields[:3])
        if m==10-fixed:
            all_unit+=1  # All moving runs are singletons, (743).
            continue
        fields.pop()  # The final field is the allowed excess.
        excess=int(fields[-1])
        bound=isqrt(4*(excess-q-5)+3)
        points.update(seeds(' '.join(fields),pair_requests=True,imbalance_bound=bound))
    words=bank.read_text().splitlines()
    assert len(words)==len(points)
    turns=grown=0
    for i,(point,line) in enumerate(zip(sorted(points),words)):
        index,length,*word=map(int,line.split())
        assert i==index and length==len(word)
        grown+=verify_paired_word(*point,word)
        turns+=length
    return all_unit,len(points),turns,grown


def check(branch,workers):
    if branch=='high':
        threshold,minimum=38,34
        jobs=[(i,32,6,6) for i in range(32)]
    elif branch=='deficit':
        threshold,minimum=32,0
        jobs=jobs_at_32()
        assert len(jobs)==30
    elif branch=='eight-singletons':
        threshold,minimum=15,0
        jobs=[(i,32,8,9) for i in range(32)]
    elif branch=='six-singletons':
        threshold,minimum=18,0
        jobs=[(i,64,6,6) for i in range(64)]
    else:
        threshold,minimum=15,0
        jobs=[(i,32,7,7) for i in range(32)]
    with TemporaryDirectory() as directory:
        work=Path(directory)
        native=work/'ten-run-geometry'
        build(PROJECT/'verify_ten_run_geometry.cpp',native)

        def shard(job):
            part,parts,low,high=job
            path=work/f'types-{part}-{low}-{high}'
            screened=branch=='six-singletons'
            cmd=[native,'--physical-types' if screened else '--types',
                 str(threshold),str(part),str(parts),str(low),str(high),path]
            output=subprocess.check_output(cmd,text=True).splitlines()
            assert len(output)==2
            head=output[0].split()
            assert head[:4]==['10','runs','120288','orders'] and head[5:]==['colourings','representatives','30477']
            status=output[1].split()
            if screened:
                assert status[0:2]==['Floor','checks'] and status[3::2]==['layouts','impossible','two-ended','left']
                calls,layouts,impossible,tests,residual=map(int,status[2::2])
                assert 0<=layouts<=calls and 0<=impossible<=calls
            else:
                assert status[:4]==['fixed','limit',str(threshold),'tests'] and status[5]=='remaining'
                tests,residual=int(status[4]),int(status[6])
            rows=[tuple(map(int,line.split())) for line in path.read_text().splitlines()]
            assert residual==len(rows) and all(len(r)==22 and r[0]>threshold for r in rows)
            assert all(low<=r[4:13].count(1)<=high for r in rows)
            return int(head[4]),tests,rows

        with ThreadPoolExecutor(workers) as pool:
            parts=list(pool.map(shard,jobs))
        tests=sum(r[1] for r in parts)
        rows=[row for part in parts for row in part[2]]
        assert len(set(rows))==len(rows)
        if branch!='deficit':
            assert sum(p[0] for p in parts)==309812
        if branch=='high':
            assert tests==285 and set(rows)==high_types()
        text=''.join(' '.join(map(str,row))+'\n' for row in rows)
        result=subprocess.check_output([native,'--lift',str(minimum)],input=text,text=True).splitlines()
        fields=result[-1].split()
        totals=tuple(int(fields[i]) for i in (1,4,6,10,13,15))
        assert totals[0]==len(rows) and totals[2]==totals[3]+totals[4] and len(result)==1+totals[-1]
        if branch=='high':assert totals==(36,15890,229,229,0,0)
        if branch=='deficit':
            assert tests==42513 and totals==(2325,3179663,2391,2391,0,0)
            assert Counter(r[0] for r in rows)=={34:1719,36:360,38:210,40:27,42:9}
        if branch=='eight-singletons':
            assert tests==131140 and totals==(8931,53971,634,625,9,3)
            bank=PROJECT/'ten_run_eight_singleton_words.txt'
            assert sha256(bank.read_bytes()).hexdigest()=='603199f09dce7256b8d6cea673e1b29face8422e8375efdb33947e106d1c5f63'
            assert check_endpoints(result[:-1],bank)==(1,2,170,322)
        if branch=='seven-singletons':
            assert tests==7364843 and totals==(256084,4558568,8257,8136,121,31)
            assert all(line.split()[2]=='11' and line.split()[-2]=='16' for line in result[:-1])
            bank=PROJECT/'ten_run_seven_singleton_words.txt'
            assert sha256(bank.read_bytes()).hexdigest()=='b658aa0e8dc7bef5ed6db0717336cc79b778ce8e4120a6209b39607ac52d03a9'
            assert check_endpoints(result[:-1],bank)==(0,30,1844,3763)
        if branch=='six-singletons':
            assert tests==8398886 and totals==(55430,4729683,14949,14904,45,0)
            assert Counter(r[0] for r in rows)=={20:29091,22:13781,24:7471,26:2423,28:1330,
                                                  30:700,32:340,34:108,36:80,38:70,40:27,42:9}
            control=work/'defect-control'
            build(PROJECT/'verify_ten_physical_defect.cpp',control)
            subprocess.run([control],check=True)
        print('Fixed threshold',threshold,'two-ended tests',tests,'residue excesses',dict(sorted(Counter(r[0] for r in rows).items())))
        print(result[-1])


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('branch',choices=('high','deficit','eight-singletons','seven-singletons','six-singletons'))
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    if args.workers<1:parser.error('Choose a positive worker count.')
    check(args.branch,args.workers)
