"""Count even triple-free 21-site boards one turn away from a certified odd straight run."""
from argparse import ArgumentParser
from collections import Counter
from itertools import permutations
from functools import cache
from math import comb, factorial
from pathlib import Path
import subprocess

from verify_twentyone_five_neighbors_without_triples import has_triple, sign, triple_free


def reduction(p,n):
    return min(tuple((x-p[0])%n for x in p),tuple((p[-1]-x)%n for x in reversed(p)))


def lists():
    n=21
    accepted=set()
    for h,bound in ((3,5),(4,6),(5,10)):
        all_lists=set()
        for e in range(-bound,bound+1):
            for s in range(n):
                for direction in (-1,1):
                    def turn(x):
                        j=(x-s)%n
                        return (s+(j+direction)%4)%n if j<4 else x%n
                    p=tuple(turn(e+i) for i in range(h))
                    if not has_triple(dict(enumerate(p)),n):all_lists.add(p)
        accepted.update(p for p in all_lists if all(p[:i] not in accepted for i in range(3,h)))
    assert Counter(map(len,accepted))=={3:90,4:10,5:16}
    return sorted(accepted)


def upper_overlap(patterns):
    n=21
    bounds=[]
    for d in range(1,11):
        total=0
        for p in patterns:
            first=dict(enumerate(p))
            for q in patterns:
                second={d+i:(d+x)%n for i,x in enumerate(q)}
                if any(i in first and first[i]!=v for i,v in second.items()):continue
                both=first|second
                if len(set(both.values()))!=len(both) or has_triple(both,n):continue
                free=n-len(both)
                total+=factorial(free)//2
        bounds.append(total)
    return bounds


@cache
def triples_inside(mask,n):
    return tuple(sum(all(mask & (1<<((s+j)%n)) for j in range(width)) for s in range(n))
                 for width in (3,4,5))


def two_term_upper(n,rows,targets):
    """Bonferroni upper bound for avoiding triples entirely within the two free sets."""
    free=rows.bit_count()
    assert free==targets.bit_count() and free>=8
    a,b,c=triples_inside(rows,n)
    x,y,z=triples_inside(targets,n)
    disjoint=(comb(a,2)-b-c)*(x*(x-1)-2*(y+z))
    assert disjoint>=0
    return (factorial(free)-a*x*factorial(free-3)+b*y*factorial(free-4)
            +c*z*factorial(free-5)+disjoint*factorial(free-6))//2


def refined_overlaps(patterns,kernel):
    n=21
    full=(1<<n)-1
    records=[]
    shapes=set()
    for d in range(1,11):
        counts=Counter()
        upper=0
        for p in patterns:
            first=dict(enumerate(p))
            for q in patterns:
                second={d+i:(d+x)%n for i,x in enumerate(q)}
                if any(i in first and first[i]!=v for i,v in second.items()):continue
                pins=first|second
                if len(set(pins.values()))!=len(pins) or has_triple(pins,n):continue
                if d<=2:
                    shape=reduction(tuple(pins[i] for i in range(len(pins))),n)
                    counts[shape]+=1
                    shapes.add(shape)
                else:
                    rows=full^sum(1<<i for i in pins)
                    targets=full^sum(1<<i for i in pins.values())
                    upper+=two_term_upper(n,rows,targets)
        records.append((counts,upper))
    exact=native_counts(kernel,n,shapes)
    return [base+sum(times*exact[p][0] for p,times in patterns.items()) for patterns,base in records]


def native_counts(kernel,n,shapes):
    rows=subprocess.check_output([kernel],input=''.join(' '.join(map(str,(n,len(p),*p)))+'\n' for p in shapes),text=True).splitlines()
    data={}
    for row in rows:
        head,counts=row.split('|')
        shape=tuple(map(int,head.split()))
        assert shape not in data
        data[shape]=tuple(map(int,counts.split()))
    assert data.keys()==set(shapes)
    return data


def run(kernel,contract):
    patterns=lists()
    shapes=Counter(reduction(p,21) for p in patterns)
    signed=native_counts(kernel,21,shapes)
    for shape,counts in sorted(signed.items()):
        print('Pinned pattern',shape,'multiplicity',shapes[shape],'even and odd',*counts,flush=True)
        if contract:assert counts==triple_free(21,shape)
    for n in (7,9):
        controls={tuple(x if x<10 else x-21+n for x in p) for p in shapes}
        counts=native_counts(kernel,n,controls)
        for p,observed in counts.items():
            literal=[0,0]
            for rest in permutations(sorted(set(range(n))-set(p))):
                board=p+rest
                if not has_triple(dict(enumerate(board)),n):literal[sign(board)]+=1
            assert tuple(literal)==observed==triple_free(n,p)
    one=sum(shapes[k]*v[0] for k,v in signed.items())
    over=upper_overlap(patterns)
    lower=21*(one-sum(over))
    print('Fixed start even',one,'pair upper counts',*over,'all starts lower bound',lower,flush=True)
    assert (one,lower)==(264_866_159_928_280_582,4_220_538_372_661_812_222)
    tight=refined_overlaps(patterns,kernel)
    assert all(a<=b for a,b in zip(tight,over))
    improved=21*(one-sum(tight))
    assert improved==4_296_491_720_175_413_304
    print('Refined pair upper counts',*tight,'all starts lower bound',improved,flush=True)
    return one,tight,improved


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--kernel',type=Path,required=True)
    p.add_argument('--contraction',action='store_true',help='Also count all eight pinned shapes by inclusion-exclusion of triple starts.')
    a=p.parse_args()
    run(a.kernel.resolve(),a.contraction)
