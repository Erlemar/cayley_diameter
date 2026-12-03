"""Check the nine-run diameter bound when the moving intervals have width at least two or three."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from filecmp import cmp
from hashlib import sha256
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_eight_gap_diameter import check_arbitrary_cuts
from verify_twentyone_adjacent_layers import PROJECT,build


EXPECTED={1:(0,0,0,0,0),2:(372,93,16368,4077,12291),
          3:(860,283,387144,70230,316914),4:(304,77,834064,481512,352552)}
DEFECTS={1:{},2:{33:116,34:116,35:140},3:{27:50,30:126,32:6,33:294,34:282,35:102},
         4:{27:40,30:32,33:32,34:40,36:128,37:32}}
PAIR_WIDTHS={1:(3686168,926860,22244640,6702709,15541931),2:(1512236,378333,66586608,13840340,52746268),
             3:(185602,47736,65302848,9108005,56194843),4:(3068,795,8611440,2068807,6542633)}
STREAMS={1:'d4793c2d6d84ddd9055667e7380121c898e14e78240766db16e9503168819c3a',
         2:'597be0afbfac7696958b6039c82e50c4d0dca5f4c1fb7076263b5d56c460b927',
         3:'943ab05eb23021ae2d88f5f4027ced50219d40cb581fda817c5d3490820de078',
         4:'6e7a54be83b154f913bf0a1207e7f51e1d50e8b7edc18d831fb8e73edf0634d1'}


def check_row(line,fixed,minimum):
    f,q,m,*tail=map(int,line.split())
    p=tuple(tail[:m]);cuts=tuple(tail[m:]);assert f==fixed and len(cuts)==fixed and cuts[-1]==m
    assert sorted(p)==list(range(m)) and all(i!=v for i,v in enumerate(p))
    actual=sum(abs(i-v) for i,v in enumerate(p))-sum(x>y for j,x in enumerate(p) for y in p[j+1:])
    assert actual==q
    starts=[0]+[i for i in range(1,m) if p[i]!=p[i-1]+1 or i in cuts or p[i] in cuts]
    widths=[v-u for u,v in zip(starts,starts[1:]+[m])]
    assert len(widths)+f==9 and min(widths)>=minimum
    assert 2*q>=2*m-len(widths)+2*(minimum-1)**2
    return q,p,cuts


def verify(work,generator,pricer,fixed,literal,minimum):
    source=work/f'cores-{fixed}'
    with source.open('w') as out:
        subprocess.run([generator,'--nine-prefixes',str(fixed),str(minimum)],stdout=out,check=True)
    if literal:
        independent=work/f'literal-{fixed}'
        with independent.open('w') as out:
            subprocess.run([generator,'--nine-wide-gaps',str(fixed),str(minimum)],stdout=out,check=True)
        assert cmp(source,independent,shallow=False)
    if minimum==3:
        cases=[check_row(row,fixed,minimum) for row in source.read_text().splitlines()]
        assert Counter(q for q,_,_ in cases)==DEFECTS[fixed]
        samples=[cases[i*len(cases)//16][1:] for i in range(16)] if cases else []
    else:
        direct=work/f'small-{fixed}'
        with direct.open('wb') as out:
            subprocess.run([generator,'--nine-control',str(fixed),str(minimum)],stdout=out,check=True)
        digest=sha256();samples=[];rng=Random(710+fixed);cutoff=minimum*(9-fixed)+2
        with direct.open('rb') as control,source.open('rb') as stream:
            for count,line in enumerate(stream,1):
                digest.update(line)
                m=int(line.split(None,3)[2])
                if m<=cutoff:assert line==control.readline()
                take=rng.randrange(count)
                if count<=32:samples.append(check_row(line,fixed,minimum)[1:])
                elif take<32:samples[take]=check_row(line,fixed,minimum)[1:]
            assert not control.readline() and count==PAIR_WIDTHS[fixed][0]
        assert digest.hexdigest()==STREAMS[fixed]
    if samples:check_arbitrary_cuts(samples,fixed)
    residual=work/f'residual-{fixed}'
    fields=subprocess.check_output([pricer,'--nine-wide',source,residual,'-1'],text=True,cwd=PROJECT).split()
    counts=tuple(int(fields[i]) for i in (1,3,7,9,12))
    assert counts==(EXPECTED if minimum==3 else PAIR_WIDTHS)[fixed] and counts[2]==sum(counts[3:])
    assert fields[-1]=='0' and residual.stat().st_size==0
    print('Fixed runs',fixed,'cores, orbits, profiles, uniform and packet certificates',*counts,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--literal',action='store_true',help='also enumerate target permutations independently of the subset recurrence')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--minimum',type=int,choices=(2,3),default=3,help='minimum length of a moving run')
    args=parser.parse_args()
    if args.workers<1:parser.error('Expected a positive worker count.')
    with TemporaryDirectory() as temp:
        work=Path(temp);core=work/'cores';price=work/'prices'
        build(PROJECT/'verify_seven_long_runs.cpp',core)
        build(PROJECT/'verify_eight_multiple_gaps.cpp',price)
        with ThreadPoolExecutor(args.workers) as pool:
            list(pool.map(lambda f:verify(work,core,price,f,args.literal,args.minimum),range(1,5)))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    main()
