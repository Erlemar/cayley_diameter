"""Certify the signed caps for disjoint increasing rank intervals at 21 sites."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, permutations, product
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_geodesic_trace import graphs
from verify_twentyone_ten_runs import order_difference, run_orders
from verify_six_long_runs import layout
from wrapped4_general import minimum_lift, outgoing_counts


CERTIFICATES={
    (5,5,37):(64,1448634240,10773,9550028,134),
    (5,5,38):(34,643870080,5137,2265220,0),
    (5,4,38):(71,13456817280,15959,13896492,0),
    (4,4,38):(76,163939991040,31047,60819786,0),
    (6,3,37):(109,27332225280,34698,66550352,496),
    (5,3,38):(119,206586616320,41940,70732088,0),
    (5,4,37):(134,32260982400,42578,101606235,738),
}
THREE_CERTIFICATES={
    (4,4,4,37):(11780,1046,119900160,26846,1977215,2),
    (5,4,3,37):(21876,5472,642140640,141094,10651808,12),
    # Additional disjoint intervals in (809).
    (4, 3, 3, 38):(22068, 5597, 39773185920, 326783, 93999416, 0),
    (5, 3, 3, 37):(17208, 4372, 5630052960, 241504, 53145198, 77),
    (4, 4, 3, 37):(36472, 4648, 5625803520, 247435, 43306026, 106),
    (3, 3, 3, 38):(44734, 3865, 237352135680, 332019, 290158694, 0),
}


def representatives(cap,width=5,other=5):
    # Previously certified widths at each distance, (671) and (684).
    need={37:(3,3,3,3,3,3,4,5,6,7,7),38:(3,3,3,3,3,3,4,4,5,6,6)}[cap]
    def offsets(length):
        return [i for i in range(21) if length<need[min(i,21-i)]]
    all_cases={(a,r,b) for a in offsets(width) for b in offsets(other) for r in range(width,22-other)
               if width<=(r+b-a)%21<=21-other}
    def orbit(a,r,b):
        inputs=(a,r,b)
        seen={inputs}
        stack=[inputs]
        while stack:
            x,s,y=stack.pop()
            images=[((-x)%21,(width-other-s)%21,(-y)%21),((-x)%21,(s+y-x)%21,(-y)%21)]
            if width==other:
                images.append((y,(-s)%21,x))
            for image in images:
                if image not in seen:
                    seen.add(image)
                    stack.append(image)
        return seen
    groups={min(orbit(*case)) for case in all_cases}
    orbits=[orbit(*case) for case in groups]
    assert set().union(*orbits)==all_cases and sum(map(len,orbits))==len(all_cases)
    return sorted(groups)


def three_placements(widths,cap):
    n=21
    need={37:(3,3,3,3,3,3,4,5,6,7,7),38:(3,3,3,3,3,3,4,4,5,6,6)}[cap]
    w,u,v=widths
    choices=[[d for d in range(n) if width<need[min(d,n-d)]] for width in widths]
    bits={width:[sum(1<<((s+i)%n) for i in range(width)) for s in range(n)] for width in widths}
    cases=set()
    for a,b in product(range(w,n-u+1),range(w,n-v+1)):
        if u==v and a>b:continue
        if bits[u][a]&bits[v][b]:continue
        for d,e,f in product(*choices):
            if (bits[w][d]|bits[u][(a+e)%n]|bits[v][(b+f)%n]).bit_count()==w+u+v:
                cases.add((d,a,e,b,f))
    raw=len(cases);reps=[]
    def orbit(case):
        d,a,e,b,f=case
        rows=[(w,0,d),(u,a,(a+e)%n),(v,b,(b+f)%n)]
        images=set()
        for inverse in (False,True):
            for sign in (-1,1):
                transformed=[]
                for width,s,t in rows:
                    if inverse:s,t=t,s
                    z=(width-1) if sign<0 else 0
                    transformed.append((width,(sign*s-z)%n,(sign*t-z)%n))
                for width,pivot,_ in transformed:
                    if width!=w:continue
                    normal=sorted([(-l,(s-pivot)%n,(t-s)%n) for l,s,t in transformed])
                    images.add((normal[0][2],*normal[1][1:],*normal[2][1:]))
        return images
    for key in sorted(cases):
        if key not in cases:continue
        group=orbit(key)
        assert group<=cases and min(group)==key
        cases-=group;reps.append(key)
    return raw,reps


def sparse_run_census(n,k,maximum):
    """Signed counts by all nonsingleton widths, using every rooted source layout."""
    counts=Counter()
    orders=run_orders(k)
    for m in range(1,min(maximum,n-k,k)+1):
        for indices in combinations(range(k),m):
            for cuts in combinations(range(1,n-k),m-1):
                parts=(0,*cuts,n-k)
                widths=[1]*k
                for i,a,b in zip(indices,parts,parts[1:]):
                    widths[i]+=b-a
                shape=tuple(sorted((widths[i] for i in indices),reverse=True))
                mask=sum((w%2)<<i for i,w in enumerate(widths))
                delta=order_difference(k,mask)
                for sign in (0,1):
                    subtotal,rest=divmod(orders+(-1)**sign*delta,2)
                    assert not rest
                    counts[shape,sign]+=subtotal
    for key in counts:
        counts[key],rest=divmod(n*n*counts[key],k)
        assert not rest
    return counts


def check_sparse_counts():
    direct=Counter()
    for p in permutations(range(7)):
        cuts=[i for i,x in enumerate(p) if (p[i-1]+1)%7!=x]
        if len(cuts)!=4:continue
        widths=[(j-i)%7 for i,j in zip(cuts,cuts[1:]+cuts[:1])]
        shape=tuple(sorted((w for w in widths if w>1),reverse=True))
        parity=sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
        direct[shape,parity]+=1
    assert direct==sparse_run_census(7,4,3)
    counts=sparse_run_census(21,12,3)
    total=tuple(sum(v for (_,p),v in counts.items() if p==s) for s in (0,1))
    assert total==(1658309013900,1658316374925)
    assert [(counts[shape,0],counts[shape,1]) for shape in ((5,4,3),(4,4,4))]==[
        (326680213860,326744489610),(54462646665,54441470580)]
    patterns=set()
    for cuts in combinations(range(1,15),5):
        edges=(0,*cuts,15)
        patterns.add(tuple(sorted(b-a for a,b in zip(edges,edges[1:]))))
    assert len(patterns)==26
    for gaps in patterns:
        p,b,_=layout((1,0,3,2,5,4),range(1,7),gaps,7)
        cuts=[i for i in range(21) if p[i]!=(p[i-1]+1)%21]
        observed=sorted((j-i)%21 for i,j in zip(cuts,cuts[1:]+cuts[:1]))
        assert b==10 and observed==sorted((1,)*6+gaps)
        assert sum(outgoing_counts(minimum_lift(p)))==107
    print('Exactly twelve runs, at most three nonsingletons, even and odd',*total,flush=True)


def fits_intervals(widths, intervals):
    if not intervals:
        return True
    first,*rest=intervals
    return any(fits_intervals((*widths[:i],w-first,*widths[i+1:]),rest)
               for i,w in enumerate(widths) if w>=first)


def unresolved_twelve_profile(shape,sign):
    """The width profiles left by (699), (730), (741), (747), and (788)."""
    if len(shape)<=3 or sum(w>2 for w in shape)<=1:
        return False
    if sign==0:
        return shape[0]<5 and shape[1]<4
    return shape[0]<6 and (shape[0]<5 or shape[1]<4) and shape[2]<4


def check_twelve_profiles(additional_intervals=False):
    counts=sparse_run_census(21,12,9)
    remaining=[set(),set()]
    for shape,sign in counts:
        if unresolved_twelve_profile(shape,sign):
            remaining[sign].add(shape)
    assert tuple(map(len,remaining))==(6,10)
    assert tuple(sum(counts[s,p] for s in remaining[p]) for p in (0,1))==(22896813203586,31729947506586)
    covered=tuple(sum(v for (s,q),v in counts.items() if q==p and s not in remaining[p]) for p in (0,1))
    assert covered==(18675177836994,9841404782244)
    assert sum(v for (s,p),v in counts.items() if not p and s[0]>=5)==12777062646852
    print('Twelve-run profiles still allowed, even and odd',*map(len,remaining),
          'certified boards on the complementary profiles',*covered,flush=True)
    if additional_intervals:
        for parity in (0,1):
            patterns=[k[:3] for k in THREE_CERTIFICATES if k[-1]%2==parity]
            remaining[parity]={shape for shape in remaining[parity]
                               if not any(fits_intervals(shape,pattern) for pattern in patterns)}
        population=[sum(counts[s,p] for s in remaining[p]) for p in (0,1)]
        print('After all certified triples, possible profiles',*map(len,remaining),
              'and populations',*population,flush=True)


def replay_three(widths,cap,cases,program,graph,environment,work,workers):
    expression=re.compile(r'Three (\d+) (\d+) (\d+) (\d+) (\d+) (\d+) raw (\d+) masks (\d+) visits (\d+) terminals (\d+)')
    def shard(batch):
        data=''.join(' '.join(map(str,row))+'\n' for row in batch)
        result=subprocess.check_output([program,str(cap),graph,*map(str,widths)],cwd=work,
                                       env=environment,input=data,text=True)
        rows=[]
        for line in result.splitlines():
            if not line.startswith('Three '):continue
            match=expression.fullmatch(line)
            assert match,line
            rows.append(tuple(map(int,match.groups())))
        assert [r[:6] for r in rows]==[(cap,*r) for r in batch]
        return tuple(map(sum,zip(*(r[6:] for r in rows))))
    with ThreadPoolExecutor(workers) as pool:
        totals=tuple(map(sum,zip(*pool.map(shard,[cases[i::workers] for i in range(min(workers,len(cases)))]))))
    print('Three intervals',*widths,'budget',cap,'orbits',len(cases),
          'initial completions, masks, visits, terminals',*totals,flush=True)
    return totals


def census(n,width,other):
    count=Counter({(1,n,0):n})  # Rotations at odd n.
    for runs in range(3,n-width-other+3):
        weights=Counter()
        for cuts in combinations(range(1,n),runs-1):
            edges=(0,*cuts,n)
            widths=tuple(b-a for a,b in zip(edges,edges[1:]))
            first,second=sorted(widths,reverse=True)[:2]
            if first>=width+other or (first>=width and second>=other):
                mask=sum((w%2)<<i for i,w in enumerate(widths))
                weights[max(widths),mask]+=1
        orders=run_orders(runs)
        for (longest,odd),weight in weights.items():
            signed=order_difference(runs,odd)
            for p in (0,1):
                number,remainder=divmod(orders+(1-2*p)*signed,2)
                assert not remainder
                count[runs,longest,p]+=weight*number
        for key in tuple(count):
            if key[0]==runs:
                count[key],remainder=divmod(n*n*count[key],runs)
                assert not remainder
    return +count


def checks():
    for w,v in [(2,2),(3,2),(4,2)]:
        direct=Counter()
        for p in permutations(range(7)):
            cuts=[i for i in range(7) if p[i]!=(p[i-1]+1)%7]
            if not cuts:
                direct[1,7,0]+=1
                continue
            def intervals(width):
                return [{(i+j)%7 for j in range(width)} for i in range(7)
                        if all(p[(i+j)%7]==(p[i]+j)%7 for j in range(width))]
            if any(a.isdisjoint(b) for a in intervals(w) for b in intervals(v)):
                sign=sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
                longest=max((b-a)%7 for a,b in zip(cuts,cuts[1:]+cuts[:1]))
                direct[len(cuts),longest,sign]+=1
        assert census(7,w,v)==direct
    counts=census(21,5,5)
    for r,expected in [(12,(163340106930,163372244805)),(13,(215316117324,215307004500))]:
        assert (counts[r,5,0],counts[r,5,1])==expected
        print('Exactly',r,'runs, longest five, even and odd',counts[r,5,0],counts[r,5,1],flush=True)
    print('Two disjoint increasing fives, even and odd',
          *(sum(v for (_,_,q),v in counts.items() if p==q) for p in (0,1)),flush=True)
    assert tuple(sum(v for (_,_,q),v in counts.items() if p==q) for p in (0,1))==(540783817581,540783814473)
    wider=census(21,5,4)
    assert tuple(sum(v for (_,_,q),v in wider.items() if p==q) for p in (0,1))==(14755132422786,14755132428057)
    five_three=census(21,5,3)
    assert tuple(sum(v for (_,_,q),v in five_three.items() if p==q) for p in (0,1))==(227490787356987,227490787568205)
    fours=census(21,4,4)
    assert tuple(sum(v for (_,_,q),v in fours.items() if p==q) for p in (0,1))==(117094217185281,117094217278752)
    six_three=census(21,6,3)
    assert tuple(sum(v for (_,_,q),v in six_three.items() if p==q) for p in (0,1))==(14944754795103,14944754680422)
    p,b,_=layout((1,0,3,2,5,4),range(1,7),(1,1,1,2,5,5),7)
    cuts=[i for i in range(21) if p[i]!=(p[i-1]+1)%21]
    assert b==10 and len(cuts)==12 and sorted((j-i)%21 for i,j in zip(cuts,cuts[1:]+cuts[:1]))[-2:]==[5,5]
    assert sum(outgoing_counts(minimum_lift(p)))==107
    p,b,_=layout((1,0,3,2,5,4),range(1,7),(1,1,1,3,3,6),7)
    breaks=[i for i in range(21) if p[i]!=(p[i-1]+1)%21]
    assert b==10 and sorted((j-i)%21 for i,j in zip(breaks,breaks[1:]+breaks[:1]))[-2:]==[3,6]
    assert sum(outgoing_counts(minimum_lift(p)))==107


def replay(cap,width,other,cases,program,graph,environment,work,strengthened=False):
    command=[str(program),str(cap),str(graph),str(width),str(other)]
    if strengthened:command.append('--strengthened')
    rows=subprocess.check_output(command,cwd=work,env=environment,
             input=''.join(f'{a} {r} {b}\n' for a,r,b in cases),text=True).splitlines()
    matches=[re.fullmatch(r'Pair (\d+) (\d+) (\d+) (\d+) raw (\d+) masks (\d+) visits (\d+) terminals (\d+)',line)
             for line in rows if line.startswith('Pair ')]
    assert all(matches) and len(matches)==len(cases)
    results=[tuple(map(int,m.groups())) for m in matches]
    assert [(c,a,r,b) for c,a,r,b,*_ in results]==[(cap,*case) for case in cases]
    stats=tuple(map(sum,zip(*(row[4:] for row in results))))
    print('Paired intervals',width,other,'budget',cap,'cases',len(cases),'initial completions, masks, visits, terminals',
          *stats,flush=True)
    return stats


def replay_pair_groups(cap,width,other,cases,program,graph,environment,work,workers):
    # This single placement uses the previously proved signed structural cuts.
    special={(10,11,10)} if (width,other,cap)==(5,4,37) else set()
    assert special<=set(cases)
    ordinary=[row for row in cases if row not in special]
    batches=[(ordinary[i::workers],False) for i in range(min(workers,len(ordinary)))]
    if special:batches.append((sorted(special),True))
    def run(batch):
        rows,use_cuts=batch
        return replay(cap,width,other,rows,program,graph,environment,work,use_cuts)
    with ThreadPoolExecutor(workers) as pool:
        return tuple(map(sum,zip(*pool.map(run,batches))))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay',type=Path,metavar='TABLE_DIRECTORY')
    cases=parser.add_mutually_exclusive_group()
    cases.add_argument('--case',type=int,nargs=3,metavar=('WIDTH','OTHER','BUDGET'))
    cases.add_argument('--triple',type=int,nargs=4,metavar=('WIDTH','SECOND','THIRD','BUDGET'))
    parser.add_argument('--workers',type=int,default=2,help='parallel placement searches')
    args=parser.parse_args()
    if args.case and tuple(args.case) not in CERTIFICATES: parser.error('Choose a certified width and budget.')
    if args.triple and tuple(args.triple) not in THREE_CERTIFICATES:parser.error('Choose a certified triple and budget.')
    if args.workers<1:parser.error('Choose a positive worker count.')
    if args.triple:
        widths=tuple(args.triple[:3]);cap=args.triple[-1];expected=THREE_CERTIFICATES[(*widths,cap)]
        raw,reps=three_placements(widths,cap)
        assert (raw,len(reps))==expected[:2]
        check_sparse_counts()
        if (*widths,cap) not in ((4,4,4,37),(5,4,3,37)):
            check_twelve_profiles(additional_intervals=True)
    else:
        checks()
        if args.case and tuple(args.case) in ((5,3,38),(5,4,37)):
            check_twelve_profiles()
    if args.replay:
        with TemporaryDirectory() as directory:
            work=Path(directory)
            program,environment=build_physical_search(args.replay,work,'verify_twentyone_two_runs.cpp')
            if args.triple:
                totals=replay_three(widths,cap,reps,program,work/f'graph{cap}',environment,work,args.workers)
                assert totals==expected[2:]
                raise SystemExit(0)
            sub=work/'refined'
            sub.mkdir()
            graphs(sub)
            for (w,v,cap),expected in CERTIFICATES.items():
                if args.case and tuple(args.case)!=(w,v,cap): continue
                cases=representatives(cap,w,v)
                stats=replay_pair_groups(cap,w,v,cases,program,sub/f'fixed{cap}',environment,work,args.workers)
                assert (len(cases),*stats)==expected
