"""Run or audit disjoint residue jobs for the open two-extra-crossing case at difference four."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import os
import shlex
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory

from verify_tight_ring_two_surplus_gaps import HERE, NEUTRAL, atoms, labeled_counts, populations, read_charts, skeletons


DIGEST = 'a9e2b9798b29d0b422b3e4927b3e34e8bd420a9103a5ff74cabdd842b426cd70'
SOURCE = HERE/'verify_tight_ring_two_surplus_gaps.cpp'


def check_long_counts(cases,catalog):
    lengths,weights=Counter(),Counter()
    for seq in cases:
        h=len(seq)
        if h<7:
            continue
        positive=sum(populations(catalog[i])[0] for i in seq)
        multiplicity=sum(seq[j:]+seq[:j]==seq for j in range(h))
        lengths[h,positive]+=1
        weights[h,positive]+=Fraction(1,multiplicity)
    assert lengths=={(7,9):28,(8,10):4}
    assert weights=={(7,9):28,(8,10):Fraction(7,2)}
    m=50
    n=2*m+4
    omitted=n*(28*comb(m-3,6)+Fraction(7,2)*comb(m-3,7))
    total=n*(m-1)*comb(m+5,m-1)//2+4*n*comb(m+3,m-1)
    assert total-omitted==19827188888 and total==73987507100


def jobs_for(cases, part):
    jobs = []
    for i,seq in enumerate(cases):
        if (len(seq)>=7) != (part=='long'):
            continue
        # A job has at most 6^5 initial representatives.
        for prefix in product(range(6),repeat=max(0,len(seq)-5)):
            jobs.append((i,seq,prefix))
    total = sum(6**(len(seq)-len(prefix)) for _,seq,prefix in jobs)
    assert total == {'short':6624432,'long':14556672}[part]
    return jobs


def row_text(job):
    i,seq,prefix = job
    line = ' '.join(map(str,(i,*seq)))
    if prefix:
        line += ' | '+' '.join(map(str,prefix))
    return line+'\n'


def audit(row, job):
    i,seq,prefix = job
    lines = row.splitlines()
    tag,key,bases,visited,small,nopen,grown = lines[-1].split()
    nums = tuple(map(int,(bases,visited,small,nopen,grown)))
    assert tag=='Family' and int(key)==i and min(nums)>=0
    assert nums[0]==6**(len(seq)-len(prefix)) and nums[1]==nums[0]+nums[4]
    assert nums[3]==len(lines)-1
    for line in lines[:-1]:
        parts=line.split()
        assert parts[0]=='Open' and int(parts[1])==i and parts[5]=='gaps'
        gaps=tuple(map(int,parts[6:]))
        assert len(gaps)==len(seq) and min(gaps)>=0 and tuple(x%6 for x in gaps[:len(prefix)])==prefix
        assert int(parts[3])>int(parts[4]) and int(parts[2])>=21
    return nums


def solve(jobs,bank,neutral,args,destination,work):
    prices = work/'prices'
    with prices.open('w') as f:
        for seq,(q,k,c,*_) in bank.items():
            print(q,k,c,*seq,file=f)
    kernel=work/'gap-check'
    if not args.audit_only:
        compiler=shlex.split(os.environ.get('CXX','c++'))
        subprocess.run([*compiler,'-O3','-std=c++17',SOURCE,'-o',kernel],check=True)
    def run(job):
        i,seq,prefix=job
        key=str(i)+'-'+(''.join(map(str,prefix)) or 'all')
        output=destination/(key+'.txt')
        if output.exists() or args.audit_only:
            return audit(output.read_text(),job)
        control=work/(key+'.in')
        control.write_text(row_text(job))
        result=subprocess.run([kernel,prices,control,str(neutral),'0'],capture_output=True,text=True)
        if result.returncode not in (0,1):
            raise RuntimeError((key,result.returncode,result.stderr))
        counts=audit(result.stdout,job)
        assert result.returncode==int(counts[3]>0)
        with NamedTemporaryFile('w',dir=destination,prefix=key+'-',delete=False) as temporary:
            temporary.write(result.stdout)
        os.replace(temporary.name,output)
        return counts
    sums=[0]*5
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for step,counts in enumerate(pool.map(run,jobs),1):
            sums=[x+y for x,y in zip(sums,counts)]
            if step%100==0:
                print('Receipts',step,'of',len(jobs),'base residues',sums[0],'open',sums[3],flush=True)
    print('Certified search coverage for this selection. Jobs, bases, visits, small, open, grown',
          len(jobs),*sums,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('receipts',type=Path)
    parser.add_argument('--part',choices=('short','long'),required=True)
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--shard',nargs=2,type=int,metavar=('INDEX','COUNT'),default=(0,1))
    parser.add_argument('--pilot',action='store_true',help='test one actual residue, with every initial gap fixed')
    parser.add_argument('--audit-only',action='store_true')
    args=parser.parse_args()
    index,total=args.shard
    if not 0<=index<total or args.workers<1 or (args.pilot and (index,total)!=(0,1)):
        parser.error('Use a positive worker count and shard with 0 <= INDEX < COUNT.')
    catalog=atoms(4)
    cases=skeletons(4,catalog)
    assert len(catalog)==203 and len(cases)==1024
    labeled_counts(4,catalog,cases)
    check_long_counts(cases,catalog)
    bank,turns,guards=read_charts(4,catalog,DIGEST)
    assert (len(bank)-guards,turns,guards)==(23536,594167,30)
    jobs=jobs_for(cases,args.part)[index::total]
    if not jobs:
        parser.error('This shard has no jobs.')
    if args.pilot:
        i,seq,_=jobs[0]
        jobs=[(i,seq,tuple(0 for _ in seq))]
    print('Difference four',args.part,'jobs',len(jobs),'chart turns',turns,flush=True)
    version=sha256((DIGEST+sha256(SOURCE.read_bytes()).hexdigest()).encode()).hexdigest()[:16]
    destination=args.receipts.resolve()/version/args.part
    destination.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory() as temporary:
        solve(jobs,bank,catalog.index(NEUTRAL),args,destination,Path(temporary))
