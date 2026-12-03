"""Verify six-pair induction for every internal ordering of a unique height-two peak."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from itertools import product
from math import comb
from pathlib import Path
import os
import shlex
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_two_surplus import ordinary_peak
from verify_tight_ring_two_surplus_gaps import HERE,NEUTRAL,component,growth_control,read_chart_file


DIGEST='49042129195e8d8910bb29acd42d39e7919c11b3a963db6a1abc84e68f5762f0'
CLAIMS={5:(252,470592,558334,0), 6:(508,3294168,4326523,0)}


def catalog():
    atoms={component(k,0) for k in range(1,10)}
    atoms.update(ordinary_peak(k,a,s,t) for k in range(2,11) for a in range(1,k)
                 for s,t in product((False,True),repeat=2))
    assert len(atoms)==189
    return sorted(atoms)


@cache
def compositions(w):
    if not w:
        return ((),)
    return tuple((j,)+rest for j in range(1,w+1) for rest in compositions(w-j))


def cyclic_lists(d,atoms):
    ids={atom:i for i,atom in enumerate(atoms)}
    cases=set()
    by_length=Counter()
    for k in range(2,d+3):
        w=d+2-k
        for h in range(w+1):
            choices=comb(w-1,h-1) if h else int(w==0)
            by_length[h+1]+=4*(k-1)*choices
        for a in range(1,k):
            for s,t in product((False,True),repeat=2):
                peak=ids[ordinary_peak(k,a,s,t)]
                for widths in compositions(w):
                    seq=(peak,)+tuple(ids[component(u+1,0)] for u in widths)
                    cases.add(min(seq[i:]+seq[:i] for i in range(len(seq))))
    assert Counter(map(len,cases))==+by_length
    return sorted(cases)


def verify(d,atoms,bank,prices,kernel,work,workers,replay,growth):
    cases=cyclic_lists(d,atoms)
    archived=(HERE/f'two_surplus_peak_gap_receipt_{d}.txt').read_text().splitlines()
    if replay:
        jobs=sorted(range(len(cases)),key=lambda i:-len(cases[i]))
        def calculate(i):
            path=work/f'job-{d}-{i}'
            path.write_text(' '.join(map(str,(i,*cases[i])))+'\n')
            result=subprocess.check_output([kernel,prices,path,str(atoms.index(NEUTRAL)),'1'],text=True)
            assert result.splitlines()==[archived[i]]
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(calculate,jobs))
    assert len(archived)==len(cases)
    seeds=visits=small=0
    for i,(seq,line) in enumerate(zip(cases,archived)):
        tag,index,b,v,s,unpriced,grown=line.split()
        assert tag=='Family' and int(index)==i and int(unpriced)==0
        assert int(b)==6**len(seq) and int(v)==int(b)+int(grown)
        assert min(int(s),int(grown))>=0
        seeds+=int(b)
        visits+=int(v)
        small+=int(s)
    assert (len(cases),seeds,visits,small)==CLAIMS[d]
    print('All peak orders, difference',d,'lists, seeds, visits, small cases',*CLAIMS[d],flush=True)
    if growth:
        turns=sum(growth_control(atoms,seq,bank) for seq in cases)
        print('Independent base and grown words',2*len(cases),'physical turns',turns,flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--difference',type=int,choices=sorted(CLAIMS))
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--replay',action='store_true',help='Repeat the native search and match every published row.')
    parser.add_argument('--growth-controls',action='store_true')
    args=parser.parse_args()
    if args.workers<1:
        parser.error('Use a positive worker count.')
    atoms=catalog()
    bank,turns,guards=read_chart_file(HERE/'two_surplus_peak_gap_charts.txt.gz',atoms,DIGEST)
    assert (len(bank),turns,guards)==(18659,566881,19)
    print('Verified physical chart bank, chart count, moves, guarded entries',len(bank),turns,guards,flush=True)
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        prices=work/'prices'
        with prices.open('w') as out:
            for seq,(q,k,c,*_) in bank.items():
                print(q,k,c,*seq,file=out)
        kernel=work/'peak-gaps'
        if args.replay:
            subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-O3','-std=c++17',
                            HERE/'verify_tight_ring_two_surplus_gaps.cpp','-o',kernel],check=True)
        for d in ([args.difference] if args.difference else sorted(CLAIMS)):
            verify(d,atoms,bank,prices,kernel,work,args.workers,args.replay,args.growth_controls)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
