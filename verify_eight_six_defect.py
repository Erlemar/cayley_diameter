"""Verify the sixth and seventh relative defect layers for eight increasing runs."""
from collections import Counter
from itertools import combinations, permutations, product
from functools import lru_cache

from verify_eight_four_cycle_growth import normalized_profiles


@lru_cache(None)
def actions(p):
    size=len(p)
    inv=tuple(p.index(i) for i in range(size))
    images=[]
    for inverse,order in enumerate((p,inv)):
        for sign in (1,-1):
            for start in range(size):
                perm=tuple(sign*(order[(start+sign*i)%size]-start)%size for i in range(size))
                gaps=tuple((start+sign*i-(sign<0))%size for i in range(size))
                images.append((perm,gaps,bool(inverse)!=(sign<0)))
    return images


def cores(size,fixed,defect=6):
    found=set()
    for p in permutations(range(size)):
        if any(i==v for i,v in enumerate(p)): continue
        q=sum(abs(v-i) for i,v in enumerate(p))-sum(a>b for i,a in enumerate(p) for b in p[i+1:])
        if q!=defect: continue
        joins=[i for i,x in enumerate(p) if p[(i+1)%size]==(x+1)%size]
        if size+fixed-len(joins)>8: continue
        for ss in combinations(range(size-1),fixed-1):
            seam={*ss,size-1}
            if size+fixed-sum(i not in seam and p[i] not in seam for i in joins)!=8: continue
            flags=tuple(int(i in seam) for i in range(size))
            key=min((a,tuple(flags[i] for i in gs)) for a,gs,_ in actions(p))
            found.add(key)
    actions.cache_clear()
    return sorted(found)


def choices(size,fixed):
    if fixed==2:
        # A twelve-site supporting interval suffices if either gap is shorter.
        low=13-size
        initial=set()
        for a,b in product(range(low,low+3),repeat=2):
            initial.update(((a,b),(a+3,b),(a,b+3)))
    else: initial=normalized_profiles(fixed)
    final=set()
    for base in initial:
        marked=tuple(i for i,v in enumerate(base) if fixed==2 or v>=4)
        # If deleting pairs gives fewer than 21 sites, retain enough pairs to
        # enter the next congruent size from 21 through 26. Smaller originals
        # are included in the full diameter results.
        needed=max(0,(21-size-sum(base)+5)//6)*2
        if needed and not marked: continue
        for increments in product(range(needed+1),repeat=len(marked)):
            if sum(increments)!=needed: continue
            g=list(base)
            for i,j in zip(marked,increments): g[i]+=3*j
            if fixed==3:
                # If all gaps but one are literal, the movable support and the
                # two shorter literal gaps may lie in a single twelve-site interval.
                if any(all(i==k or i not in marked for i in range(3)) and
                       size+sum(g)-g[k]<=12 for k in range(3)): continue
            final.add((tuple(g),marked))
    return sorted(final)


def seed_charts(fixed,defect=6,support=None):
    unique=set()
    sizes=[support] if support is not None else range(7,defect+(8-fixed)//2+1)
    for size in sizes:
        profiles=choices(size,fixed)
        for p,flags in cores(size,fixed,defect):
            stabilizer=[(indices,reverse) for q,indices,reverse in actions(p)
                        if q==p and tuple(flags[i] for i in indices)==flags]
            slots=[i for i,v in enumerate(flags) if v]
            for g,marked in profiles:
                physical=[0]*size
                for i,length in zip(slots,g): physical[i]=length
                physical=tuple(physical); n=size+sum(g)
                marks=tuple(slots[i] for i in marked)
                for b in range((n-17+1)//2,(n+17)//2+1):
                    # Marked status is determined by the profile and physically
                    # transforms with the gaps. Compare only the same oriented core.
                    key=min((tuple(physical[i] for i in js),n-b if reverse else b,
                             tuple(j for j,i in enumerate(js) if i in marks))
                            for js,reverse in stabilizer)
                    unique.add((p,*key))
        actions.cache_clear()
    return sorted(unique)


def rectangle_control(p,g,b,marked,bound,defect=6):
    from verify_eight_alternating_runs import physical
    from verify_eight_four_cycle_growth import weighted_layout
    from verify_eight_six_defect_rectangles import rectangle_route
    enlarged=list(g)
    positive=sum(x>i for i,x in enumerate(p))
    # Add complete opposing pairs until the seed's selected fixed quota fits.
    while True:
        for j in marked:
            enlarged[j]+=6
        b+=3*len(marked)
        if 0<=b-positive<=sum(enlarged):
            break
    gaps=[i for i,v in enumerate(g) if v]
    donor=max(gaps,key=enlarged.__getitem__)
    picked=[]
    remaining=b-positive
    for i in gaps:
        if remaining<=enlarged[donor]: break
        if i!=donor:
            remaining-=enlarged[i]
            picked.append(i)
    assert 0<=remaining<=enlarged[donor]
    routes=[(*rectangle_route(p,enlarged,donor,remaining,enlarged[donor]-remaining,picked,cut,flip,defect),cut)
            for cut in gaps for flip in (False,True)]
    price,data,cut=min(routes,key=lambda v:v[0])
    assert price<=bound
    source,target,widths,n,quota,_,_=data
    assert quota==b
    at={v:sum(widths[u] for u in target[:i]) for i,v in enumerate(target)}
    actual=[(at[v]+t+b)%n for v in source for t in range(widths[v])]
    expected,_=weighted_layout(p,(1,)*len(p),enlarged,b)
    start=(cut+1+sum(enlarged[:cut+1]))%n
    assert actual==[(expected[(i+start)%n]-start)%n for i in range(n)]
    return physical(data,price)


def verify_batch(task):
    from verify_eight_four_cycle_growth import standard_gaps,verify_multiple_word,weighted_layout
    from verify_eight_six_defect_rectangles import representative,worst_excess
    defect,batch=task
    ordinary=recorded=rectangles=seed_turns=grown_turns=rectangle_turns=maximum=0
    for i,(p,g,b,marked),saved in batch:
        widths=(1,)*len(p)
        board,cuts=weighted_layout(p,widths,g,b)
        n=len(board)
        assert n>=21 and sum(board[(j+1)%n]!=(v+1)%n for j,v in enumerate(board))==8
        if saved is not None:
            word=[x-32 for x in saved]
            recorded+=1
        else:
            word=standard_gaps(board,b,[cuts[j] for j in marked],False)
            if word is None:
                normalized=tuple(representative(x) if j in marked else x for j,x in enumerate(g))
                excess=worst_excess(p,normalized,marked,b%3,defect)
                assert excess<=defect+(2*b-n)**2//4+4,(i,p,g,b)
                rectangle_turns+=rectangle_control(p,g,b,marked,excess,defect)
                maximum=max(maximum,excess)
                rectangles+=1
                continue
            ordinary+=1
        seed_turns+=len(word)
        grown_turns+=verify_multiple_word(p,widths,g,b,marked,word)
    return ordinary,recorded,rectangles,seed_turns,grown_turns,rectangle_turns,maximum


def check_reduction(fixed,defect=6):
    from random import Random
    rng=Random(697+fixed)
    for m in range(7,defect+(8-fixed)//2+1):
        seeds=set(choices(m,fixed))
        for _ in range(2500):
            g=[rng.randrange(1,45) for i in range(fixed)]
            n=m+sum(g)
            if n<=20 or m+sum(g)-max(g)<=12:
                continue
            low=13-m if fixed==2 else 4
            base=[x if x<low else low+(x-low)%3 for x in g]
            marked=tuple(i for i,x in enumerate(g) if x>=low)
            assert marked and (fixed!=2 or len(marked)==2)
            deleted=sum((x-y)//3 for x,y in zip(g,base))
            if deleted%2:
                j=next(i for i,x in enumerate(g) if x>base[i])
                base[j]+=3
                deleted-=1
            while m+sum(base)<21:
                for _ in range(2):
                    j=next(i for i,x in enumerate(g) if x>base[i])
                    base[j]+=3
                deleted-=2
            assert (tuple(base),marked) in seeds
            assert deleted>=0 and n-(m+sum(base))==3*deleted and deleted%2==0


def verify(fixed,workers,defect=6):
    from concurrent.futures import ProcessPoolExecutor
    from hashlib import sha256
    from pathlib import Path
    import gzip
    hashes={(6,2):'12202e888fb2cf96a67ce2a7ddabf34efa7429c898962cc3602f399781e17bb1',
            (6,3):'7ae9b48bc2e13fc13d6a24f647b376bf2fe17b8f14a60c4ff5a5a22b0b21812b',
            (7,2):'a59db2418cbdc75787277e342fb2a022c89569d8edf16537e0322925ec0f0a36',
            (7,3):'d3d701e8044093ea18438da1bfc245342d0621cb92b4d12ffe455e438747a930'}
    check_reduction(fixed,defect)
    if defect==6:
        charts=seed_charts(fixed)
    else:
        charts=[chart for m in range(7,defect+(8-fixed)//2+1) for chart in seed_charts(fixed,defect,m)]
    census=Counter(len(p) for p,*_ in charts)
    sizes={(6,2):{7:65826,8:92943,9:23850}, (6,3):{7:214761,8:114019},
           (7,2):{7:78237,8:155706,9:160680,10:39159}, (7,3):{7:130827,8:209938,9:132551}}
    key=defect,fixed
    assert census==sizes[key]
    print('Relative defect',defect,'fixed gaps',fixed,'orbits by moved support',sorted(census.items()),flush=True)
    layer={6:'six',7:'seven'}[defect]
    bank=Path(__file__).with_name(f'eight_{layer}_defect_{fixed}_gap_words.txt.gz')
    assert sha256(bank.read_bytes()).hexdigest()==hashes[key]
    words={}
    with gzip.open(bank,'rt') as file:
        for line in file:
            i,k,*word=map(int,line.split())
            assert 0<=i<len(charts) and i not in words and len(word)==k
            words[i]=bytes(x+32 for x in word)
    expected={(6,2):(73914,108511,194), (6,3):(163405,165105,270),
              (7,2):(206198,227263,321), (7,3):(257166,215640,510)}[key]
    assert len(words)==expected[1]
    def batches():
        for start in range(0,len(charts),1024):
            yield defect,[(i,charts[i],words.get(i)) for i in range(start,min(start+1024,len(charts)))]
    if workers==1:
        parts=list(map(verify_batch,batches()))
    else:
        with ProcessPoolExecutor(workers) as pool:
            parts=list(pool.map(verify_batch,batches()))
    counts=tuple(map(sum,zip(*(p[:-1] for p in parts))))
    assert counts[:3]==expected
    expected_turns={(6,2):(8214533,26251778,15225), (6,3):(14655530,49382564,24668),
                    (7,2):(19402707,62209758,24083), (7,3):(21415228,69544144,44971)}
    assert counts[3:]==expected_turns[key]
    maximum=max(v[-1] for v in parts)
    assert maximum=={(6,2):58,(6,3):46,(7,2):50,(7,3):44}[key]
    print('Ordinary, recorded and rectangle families; seed, grown and rectangle turns; maximum rectangle excess',
          *counts,maximum,flush=True)


if __name__=='__main__':
    import argparse
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixed',type=int,choices=(2,3))
    parser.add_argument('--defect',type=int,choices=(6,7),default=6)
    parser.add_argument('--workers',type=int,default=1)
    args=parser.parse_args()
    if args.workers<1: parser.error('Expected a positive worker count.')
    verify(args.fixed,args.workers,args.defect)
