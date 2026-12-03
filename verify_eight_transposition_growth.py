"""Reduce two swapped pairs of moving slots with four arbitrary fixed gaps to seed boards."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import argparse
from itertools import product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_eight_alternating_runs import defect
from verify_eight_four_cycle_growth import (canonical_weighted_chart, load_words, multiple_controls,
    normalized_profiles, standard_gaps, verify_multiple_word, weighted_layout)
from verify_twentyone_adjacent_layers import build
from wrapped4_general import minimum_lift, outgoing_counts


def skeletons():
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'prices'
        build(Path(__file__).with_name('verify_eight_alternating_runs.cpp'),exe)
        rows=[tuple(map(int,l.split())) for l in subprocess.check_output([str(exe)],text=True).splitlines()]
    prices={row[:8]:row[8] for row in rows}
    result=defaultdict(set)
    for p in sorted({r[:4] for r in rows}):
        if any(p[p[i]]!=i for i in range(4)): continue
        cycles=[(i,j) for i,j in enumerate(p) if i<j]
        for u,v in product(range(1,11),repeat=2):
            w=[0]*4
            for (i,j),length in zip(cycles,(u,v)):
                w[i]=w[j]=length
            w=tuple(w)
            q=defect(p,w)
            maximum=prices[p+tuple(k if k==1 else 2+(k-2)%3 for k in w)]
            if sum(w)<=6 or q<=5 or q+4>=maximum: continue
            canonical=canonical_weighted_chart(p,w,(1,1,1,1),1)[:2]
            for e in range(12):
                if q+e*e//4+4<maximum: result[canonical].add(e)
    return result


def weighted_seeds():
    rows=normalized_profiles()
    unique=set()
    for (p,w),allowed in skeletons().items():
        for g in rows:
            n=sum(w)+sum(g)
            for e in allowed:
                if (n+e)%2: continue
                for b in {(n+e)//2,(n-e)//2}: unique.add(canonical_weighted_chart(p,w,g,b))
    return sorted(unique)


def verify_batch(rows):
    finite=ordinary=banked=promoted=turns=grown=0
    for i,(dest,w,g,b),word in rows:
        n=sum(w)+sum(g)
        marked=[j for j,x in enumerate(g) if x>3]
        if not marked and n<=20:
            assert word is None
            finite+=1
            continue
        if i==16831:
            assert (dest,w,g,b)==((1,0,3,2),(1,1,4,4),(4,1,2,1),4) and word is None
            # Its 18-site base is known. Every larger member of this
            # single-gap family adds an even positive number of triples.
            g=(10,1,2,1); b=7
            promoted+=1
        p,cs=weighted_layout(dest,w,g,b)
        if word is None:
            word=standard_gaps(p,b,[cs[j] for j in marked],False)
            assert word is not None,i
            ordinary+=(i!=16831)
        else: banked+=1
        turns+=len(word)
        grown+=verify_multiple_word(dest,w,g,b,marked,word)
    return finite,ordinary,banked,promoted,turns,grown


def extremizers():
    for n in range(14,181,2):
        if n%3==0: continue
        p,_=weighted_layout((1,0,3,2),(1,)*4,(1,1,1,n-7),n//2)
        assert sum(p[(i+1)%n]!=(v+1)%n for i,v in enumerate(p))==8
        t=sum(outgoing_counts(minimum_lift(p)))
        assert t==n*n//4-2 and t//3+t%3==(n*n//4+4)//3


if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=1)
    args=parser.parse_args()
    if args.workers<1: parser.error('Expected a positive worker count.')
    multiple_controls()
    extremizers()
    cases=weighted_seeds()
    assert len(cases)==96264
    print('Two-transposition seed orbits',len(cases),'sizes',
          min(sum(w)+sum(g) for _,w,g,_ in cases),max(sum(w)+sum(g) for _,w,g,_ in cases),flush=True)
    saved=load_words('eight_alternating_transpositions_words.txt.gz',
                     '4599247f571f814b6bb08e14e8785dbed33e415e90fb8a1fc0a37ca961dbcb04')
    assert len(saved)==20033 and saved.keys()<=set(range(len(cases)))
    rows=[(i,case,saved.get(i)) for i,case in enumerate(cases)]
    if args.workers==1: totals=verify_batch(rows)
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            totals=tuple(map(sum,zip(*pool.map(verify_batch,[rows[i::args.workers] for i in range(args.workers)]))))
    assert totals==(1924,74306,20033,1,5895248,17861602)
    print('Finite, ordinary, recorded and enlarged starting seeds, physical seed and enlarged turns',*totals,flush=True)
