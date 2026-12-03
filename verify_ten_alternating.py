"""Verify the ten-run diameter bound at a canonical rotation with five fixed runs."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import permutations, product
from math import isqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_eight_gap_diameter import check_arbitrary_cuts
from verify_twentyone_adjacent_layers import PROJECT, build


def defect(p):
    return sum(abs(i-v) for i,v in enumerate(p))-sum(x>y for i,x in enumerate(p) for y in p[i+1:])


def check_orders():
    geometries=Counter()
    count=Counter()
    samples=[]
    for order in permutations(range(5)):
        if any(i==v for i,v in enumerate(order)):continue
        cycles=[]
        remaining=set(order)
        while remaining:
            i=min(remaining);cycle=[]
            while i in remaining:
                cycle.append(i);remaining.remove(i);i=order[i]
            cycles.append(cycle)
        cycles.sort(key=len,reverse=True)
        sizes=tuple(map(len,cycles))
        base=defect(order)
        geometries[sizes,base]+=1
        for widths in product(*(range(1,isqrt(198//k)+1) for k in sizes)):
            # The sites in source slot i are sent to slot order[i].
            width=[next(w for w,cycle in zip(widths,cycles) if i in cycle) for i in range(5)]
            starts=[sum(width[:i]) for i in range(6)]
            p=tuple(starts[j]+a for i,j in enumerate(order) for a in range(width[i]))
            if sizes==(5,):q=base*widths[0]**2
            else:
                u,v=widths
                q=2*u*u+v*v+(base-3)*u*v
            assert q==defect(p) and 2*q>=sum(w*w for w in width)
            if 6<=q<=99:
                count[min(width)==1]+=1
                if len(samples)<32 and count[min(width)==1]%5==0:samples.append((p,tuple(starts[1:])))
    assert geometries=={((5,),4):22,((5,),6):2,((3,2),3):10,((3,2),5):10}
    assert count=={False:572,True:262}
    check_arbitrary_cuts(samples,5)
    print('Derangements by cycle sizes and unit defect',dict(geometries),flush=True)


def verify(directory,workers):
    orders=directory/'slots';price=directory/'price'
    build(PROJECT/'verify_ten_alternating.cpp',orders)
    build(PROJECT/'verify_ten_low_defects.cpp',price)
    def run(job):
        mode,shard=job
        left=directory/f'remaining-{mode}-{shard}'
        line=subprocess.check_output([orders,'6','99','104',str(mode),str(shard),'8',left],text=True)
        counts=tuple(map(int,line.split()[1::2]))
        assert len(counts)==7 and counts[3]==sum(counts[4:])
        with left.open() as inp:
            result=subprocess.run([price,'--price'],stdin=inp,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                                  text=True,check=True)
        fields=result.stderr.split()
        seen,closed,opened=map(int,(fields[2],fields[5],fields[7]))
        assert seen==counts[-1] and closed==seen and opened==0 and not result.stdout
        return mode,(*counts,closed,opened)
    with ThreadPoolExecutor(workers) as pool:
        results=list(pool.map(run,product((2,-1),range(8))))
    for mode,expected in ((2,(572,174,0,15016896,6840417,8176479,0,0,0)),
                          (-1,(262,79,1,6731712,586818,6143090,1804,1804,0))):
        row=tuple(map(sum,zip(*(r for m,r in results if m==mode))))
        assert row==expected
        print('With moving singleton' if mode==-1 else 'Without moving singleton',*row,flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    if args.workers<1:parser.error('Worker count must be positive.')
    check_orders()
    with TemporaryDirectory() as tmp:verify(Path(tmp),args.workers)
