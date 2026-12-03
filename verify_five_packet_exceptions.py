"""Price marked packets and check the relative orders of five independent labels."""
import argparse
from collections import Counter
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_four_packet_exceptions import covered_runs, joint_runs
from verify_five_run_steps import replay as replay_word
from verify_packet_exceptions import assignments, best_rectangles, plan, prices, replay
from verify_three_exceptions import canonical, describe, expanded_orders, layout
from verify_twentyone_adjacent_layers import PROJECT, build
from wrapped4_runs import sorting_word


def controls(exe):
    rng=Random(537591)
    rows=[];answers=[]
    for k in range(3,8):
        for _ in range(90):
            perm=list(range(k));rng.shuffle(perm)
            cut=rng.randrange(k+1)
            ranks=tuple(x-k*(x>=cut) for x in perm)
            sizes=tuple(rng.choice((1,1,1,2,3)) for i in range(k))
            bound=best_rectangles(ranks,sizes)[0]
            for limit in {max(0,bound-1),bound}:
                rows.append(f'P {k} {limit} '+' '.join(f'{v} {w}' for v,w in zip(ranks,sizes)))
                answers.append(int(limit>=bound))
    result=subprocess.check_output([exe],input='\n'.join(rows)+'\n',text=True)
    assert list(map(int,result.split()))==answers
    totals=[0,0,0]
    for k in range(4,14):
        for _ in range(8):
            length,excess=replay(rng,5,k)
            assert excess<=38
            totals[0]+=1;totals[1]+=length;totals[2]=max(excess,totals[2])
    print('Rectangle thresholds',len(rows),'labeled words, turns, maximum certified excess',*totals,flush=True)


def donor_tables():
    for d,expected in [(0,[38]),(3,[38,28,28,38]),(6,[38,28,22,14,22,28,38])]:
        assert prices(5,d)==expected
        print('Five singleton donor width',d,'excesses',*expected,flush=True)


def one_sided(exe):
    """Retain a whole fixed triple of one winding and a moving triple of the other."""
    def placements(order):
        return [(*order[:i],5,*order[i:]) for i in range(6)]
    def ranks(src,dst,bits,parts,prefix,donor):
        def expand(seq):
            return [(x,j,w) for x in seq for j,w in enumerate((1,) if x<5 else parts)]
        s=expand(src);t={(x,j):i for i,(x,j,w) in enumerate(expand(dst))}
        g=len(prefix);n=g+len(s)
        return (tuple((i-n*donor,w) for i,w in enumerate(prefix))+
                tuple((g+t[x,j]-n*bits[x],w) for x,j,w in s))
    remaining=[];legal=0
    for order in permutations(range(5)):
        for flags in product((0,1),repeat=5):
            plain=tuple(order.index(i)-5*flags[i] for i in range(5))
            price=best_rectangles(plain,(1,)*5)[0]
            for donor in (0,1):
                bits=(*flags,1-donor)
                for src in placements(tuple(range(5))):
                    for dst in placements(order):
                        if any(dst.index(x)>dst.index(y) and bits[x]<bits[y]
                               for i,x in enumerate(src) for y in src[i+1:]):continue
                        legal+=1
                        if price>28:remaining.append((src,dst,bits,donor))
    assert (legal,len(remaining))==(79962,2166)
    for g,parts,expected in [(0,(3,),878),(1,(),130),(1,(3,),50),(0,(1,2),44),
                             (0,(2,1),42),(1,(1,2),12),(1,(2,1),4)]:
        prefixes={tuple(w for w,_ in bands) for bands in assignments(3*g,0)}
        def variants(case):
            s,t,b,f=case
            return [ranks(s,t,b,parts,pre,f) for pre in prefixes]
        rows=sorted({row for case in remaining for row in variants(case)})
        data=''.join(f'P {len(row)} 28 '+' '.join(str(x) for a in row for x in a)+'\n' for row in rows)
        values=list(map(int,subprocess.check_output([exe],input=data,text=True).split()))
        assert len(values)==len(rows)
        passed={row for row,value in zip(rows,values) if value}
        remaining=[case for case in remaining if not any(row in passed for row in variants(case))]
        assert len(remaining)==expected
    exceptions=set()
    for o in [(1,0,4,3,2),(2,1,0,4,3)]:
        exceptions.add(((5,0,1,2,3,4),(*o,5),(0,0,0,0,0,1),0))
        exceptions.add(((0,1,2,3,4,5),(5,*o),(1,1,1,1,1,0),1))
    assert set(remaining)==exceptions
    print('One fixed and one opposite moving triple',legal,'marked orders, four exceptional orders',flush=True)


def size_remainders(n,details=False):
    """Integer outer bound on unresolved strata, including the actual two quotas."""
    tables=((38,),(38,28,28,38),(38,28,22,14,22,28,38))
    total=(n-5)//3;top=n*n//4;cap=(top+4)//3;openq=Counter();parameters=set()
    for q in range(6,34):
        for b in range(1,n):
            area=b*(n-b)-q
            limit=3*(cap+1+(cap+1-area)%2)-area-1
            if limit>=38:continue
            for k in range(min(total,q//3)+1):
                f=total-k;g=(f+4)//5
                for t in range(min(5,2*q-5*k)+1):
                    h=5-t
                    if t==0 or 3*k+t<=6 or 2*(k+t)<=9 or f+h==0:continue
                    for p in range(k+1):
                        if f==0 and p in (0,k) and min(b,n-b)>5:continue
                        for sp in range(t+1):
                            pos=3*p+sp;neg=3*(k-p)+t-sp
                            if max(pos,neg)>q or pos>b or neg>n-b:continue
                            x,y=b-pos,n-b-neg
                            need=3 if q==6 else 2
                            if q<=17 and g>=need and min(x,y)-h>=3*need:continue
                            best=1000
                            for selected in range(h+1):
                                L=x-selected
                                if not 0<=L<=3*f:continue
                                lower=sp+selected;upper=5-lower
                                if f and L%3==0:
                                    for available,movers,own in [(3*f-L,p,lower),(L,k-p,upper)]:
                                        if available>=3 and movers and (own or 5*k+t+3*movers>2*q or
                                                max(pos,neg)+2*movers>q):best=min(best,28)
                                for guard in range(min(2,g)+1):
                                    for e in range(L%3,3*guard+1,3):
                                        if 0<=L-e<=3*(f-guard):best=min(best,tables[guard][e])
                            if best>limit:
                                openq[q]+=1
                                if details:parameters.add((k,q,t,p,sp,b))
    return parameters if details else openq


def python_donor_fits(order,bits,g,e,limit):
    return plan(order,bits,3*g,e)[0]<=limit


@lru_cache(None)
def gap_capacity(n,q,k,p,order,signs,b,i,j,fits=python_donor_fits):
    f=(n-5)//3-k;area=b*(n-b)-q;cap=(n*n//4+4)//3
    limit=3*(cap+1+(cap+1-area)%2)-area-1
    seq=tuple((i+r)%5 for r in range(5));here=tuple((order[r]-j)%5 for r in seq)
    best=f+1
    for flags in product(*[(1,) if s>0 else (0,) if s<0 else (0,1) for s in signs]):
        L=b-3*p-sum(flags)
        if not 0<=L<=3*f:continue
        bits=tuple(flags[r]+(order[r]<j)-(r<i) for r in seq)
        assert all(v in (0,1) for v in bits)
        for g in range(min(3,f,best-1)+1):
            if any(0<=L-e<=3*(f-g) and fits(here,bits,g,e,limit) for e in range(L%3,3*g+1,3)):
                best=g;break
    return best-1


def forty_seven():
    params=size_remainders(47,True)
    assert len(params)==18 and {q for _,q,*_ in params}=={22}
    for k,q,t,p,sp,b in params:
        assert max(3*p+sp,3*(k-p)+t-sp)==q
    totals=Counter()
    for k in (6,7):
        m=3*k+5
        for indices in combinations(range(k+5),5):
            s=[];triples=[];at=0
            for i in range(k+5):
                if i in indices:s.append(at);at+=1
                else:triples.append(at);at+=3
            for d in (-1,1):
                dest={i+d+j for i in triples for j in range(3)}
                if min(dest)<0 or max(dest)>=m:continue
                for order in permutations(sorted(set(range(m))-dest)):
                    image=list(range(m))
                    for i in triples:
                        for j in range(3):image[i+j]=i+j+d
                    for i,j in zip(s,order):image[i]=j
                    if sum((j-i)*d>0 for i,j in enumerate(image))!=22:continue
                    q,p,signs,o,cuts=describe(tuple(s),tuple(image))
                    if q!=22:continue
                    b=23 if d>0 else 24
                    f=14-k
                    cells=sorted(set(cuts.values()))
                    caps=[gap_capacity(47,q,k,p,o,signs,b,i,j) for i,j in cells]
                    assert min(caps)<0 or sum(caps)<f
                    totals[d,k]+=1
    assert totals=={(-1,6):210,(1,6):210,(-1,7):3300,(1,7):3300}
    print('Forty-seven sites, signed triple directions and counts',dict(sorted(totals.items())),flush=True)


def targeted_control(generator):
    ordinary=subprocess.check_output([generator,'--five','6','7'],text=True).splitlines()
    keys=set()
    for line in ordinary:
        k,*v=map(int,line.split())
        q,p,signs,_,_=describe(tuple(v[:5]),tuple(v[5:]))
        keys.add((k,q,sum(x!=0 for x in signs),p,signs.count(1)))
    data=''.join(' '.join(map(str,key))+'\n' for key in sorted(keys))
    targeted=subprocess.check_output([generator,'--target-five'],input=data,text=True).splitlines()
    assert sorted(targeted)==sorted(ordinary) and len(set(ordinary))==len(ordinary)==1498


def finite_size(n,exe,generator,work):
    widths={}
    for k,q,t,p,sp,b in size_remainders(n,True):
        widths.setdefault((k,q,t,p,sp),[]).append(b)
    data=''.join(' '.join(map(str,key))+'\n' for key in sorted(widths))
    path=work/'targeted'
    with path.open('w') as out:
        subprocess.run([generator,'--target-five'],input=data,text=True,stdout=out,check=True)
    totals=Counter();remaining=Counter();parents=Counter();orbits=set()
    with subprocess.Popen([exe],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True) as helper:
        @lru_cache(None)
        def fits(order,bits,g,e,limit):
            row=' '.join(f'1 {v} {bit}' for v,bit in zip(order,bits))
            print(f'E 5 {limit} {g} {e} '+row,file=helper.stdin,flush=True)
            reply=helper.stdout.readline().strip()
            assert reply in ('0','1')
            return reply=='1'
        with path.open() as source:
            for line in source:
                k,*v=map(int,line.split());s=tuple(v[:5]);im=tuple(v[5:])
                q,p,signs,order,cuts=describe(s,im)
                key=(k,q,sum(z!=0 for z in signs),p,signs.count(1))
                assert key in widths
                totals[q]+=1;f=(n-5)//3-k;cells=tuple(sorted(set(cuts.values())))
                for b in widths[key]:
                    caps=tuple(gap_capacity(n,q,k,p,order,signs,b,i,j,fits) for i,j in cells)
                    if min(caps)<0 or sum(caps)<f:continue
                    remaining[q]+=1
                    for z in expanded_orders(im,cuts,cells,caps,f):
                        r=sum(z[(i+1)%n]!=(j+1)%n for i,j in enumerate(z))
                        fixed=sum(i==j and z[i-1]!=(i-1)%n for i,j in enumerate(z))
                        if covered_runs(r,fixed,q):continue
                        parents[q]+=1
                        orbits.add(canonical(tuple((v+b)%n for v in z)))
        helper.stdin.close();assert helper.wait()==0
    print('Size',n,'reduced layouts',sum(totals.values()),'remaining layouts',sum(remaining.values()),
          'parents',sum(parents.values()),'physical orbits',len(orbits),flush=True)
    if n==44:assert (sum(totals.values()),remaining,parents,len(orbits))==(69008,{23:3300},{23:1150},59)
    turns=0
    if n==41:
        assert (sum(totals.values()),remaining,parents,len(orbits))==(93740,{20:4900},{20:284250},5534)
        bank=PROJECT/'five_exception_41_words.txt.gz'
        assert sha256(bank.read_bytes()).hexdigest()=='ce374fe5bb621e22bd63f6a59a4eaf90412374a4d055bd529a57da727421b223'
        with gzip.open(bank,'rt') as words:
            for i,board in enumerate(sorted(orbits)):
                index,length,*word=map(int,next(words).split())
                assert index==i and len(word)==length<=140
                replay_word(board,word);turns+=length
            assert not words.readline()
        assert turns==773666
    else:
        for board in sorted(orbits):
            word=sorting_word(board)[0]
            assert len(word)<=(n*n//4+4)//3
            replay_word(board,word);turns+=len(word)
    print('Physical words and turns',len(orbits),turns,flush=True)


def rich_queries(exe,requests,donors):
    keys=sorted(requests)
    lines=[]
    for marked,residue,limit in keys:
        values=' '.join(str(x) for block in marked for x in block)
        lines.append(f'G {len(marked)} {limit} {donors} {residue} '+values)
    result=subprocess.check_output([exe],input='\n'.join(lines)+'\n',text=True)
    answers=list(map(int,result.split()))
    assert len(answers)==len(keys) and all(v in (0,1) for v in answers)
    return {key for key,ok in zip(keys,answers) if ok}


def bases(path):
    with path.open() as source:
        for line in source:
            k,*v=map(int,line.split())
            s,p=tuple(v[:5]),tuple(v[5:])
            q,_,signs,order,cuts=describe(s,p)
            assert len(p)==3*k+5 and 6<=q<=17
            yield k,s,p,q,signs,tuple(zip((1,)*5,order,signs)),cuts


def mixed_runs(p,cuts,q):
    others=sorted(set(cuts)-{0})
    for bits in range(1<<len(others)):
        occupied={0}|{j for i,j in enumerate(others) if (bits>>i)&1}
        r,f=joint_runs(p,occupied)
        if not covered_runs(r,f,q):return True
    return False


def marked_order(s,p,chosen):
    widths={j:1 for j in s}
    for start,parts in chosen:
        for w in parts:
            widths[start]=w
            start+=w
    targets=sorted(p[j] for j in widths)
    return tuple((widths[i],targets.index(p[i]),(p[i]>i)-(p[i]<i)) for i in sorted(widths))


@lru_cache(None)
def alternatives(s,p,count,split):
    triples=sorted(layout(len(p),s)-set(s))
    pieces={0:((3,),),1:((1,2),(2,1)),2:((1,1,1),)}[split]
    return tuple(marked_order(s,p,zip(selected,parts)) for selected in combinations(triples,count)
                 for parts in product(pieces,repeat=count))


def check_large(exe,path):
    requests=set();counts=Counter();small=Counter()
    for k,s,p,q,signs,marked,_ in bases(path):
        counts[k,q]+=1
        if 3*k+sum(z!=0 for z in signs)<=6:
            small[k,q]+=1;continue
        requests.update((marked,r,q+4) for r in range(3))
    passed=rich_queries(exe,requests,2)
    pending=[];before_runs=0
    for k,s,p,q,signs,marked,cuts in bases(path):
        if 3*k+sum(z!=0 for z in signs)<=6:continue
        residues=[r for r in range(3) if (marked,r,q+4) not in passed]
        before_runs+=len(residues)
        if residues and mixed_runs(p,cuts,q):pending.extend((q,r,s,p) for r in residues)
    print('Reduced layouts',sum(counts.values()),'small support',sum(small.values()),
          'initial donor queries',len(requests),'remaining before and after runs',before_runs,len(pending),flush=True)
    assert (sum(counts.values()),sum(small.values()),len(requests),before_runs,len(pending))==(
        502708,199,26388,334,318)
    stages=[(1,0,2,326,{6:38,8:30}),(1,1,2,128,{6:10}),
            (0,0,3,6,{6:4}),(1,0,3,4,{})]
    for count,split,donors,number,expected in stages:
        queries={(marked,r,q+4) for q,r,s,p in pending for marked in alternatives(s,p,count,split)}
        passed=rich_queries(exe,queries,donors)
        pending=[(q,r,s,p) for q,r,s,p in pending
                 if not any((m,r,q+4) in passed for m in alternatives(s,p,count,split))]
        assert len(queries)==number and Counter(q for q,*_ in pending)==expected
        print('Moving triples, split mode, donors',count,split,donors,'queries',len(queries),
              'remaining by defect',dict(sorted(Counter(q for q,*_ in pending).items())),flush=True)
        alternatives.cache_clear()
        if not pending:break
    return pending


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--large',action='store_true')
    parser.add_argument('--sizes',action='store_true')
    parser.add_argument('--finite-size',type=int,choices=(41,44))
    parser.add_argument('--remaining',type=Path)
    args=parser.parse_args()
    with TemporaryDirectory() as tmp:
        work=Path(tmp);exe=work/'rectangles'
        build(PROJECT/'verify_five_packet_rectangles.cpp',exe)
        if args.finite_size:
            generator=work/'enumerate';build(PROJECT/'enumerate_three_exceptions.cpp',generator)
            targeted_control(generator)
            finite_size(args.finite_size,exe,generator,work)
        elif args.sizes:
            one_sided(exe)
            for n in range(23,86,3):
                counts=size_remainders(n)
                if n>=50:assert not counts
                print('Size',n,'remaining parameter counts by relative defect',dict(sorted(counts.items())),flush=True)
            forty_seven()
        elif args.large:
            generator=work/'enumerate';build(PROJECT/'enumerate_three_exceptions.cpp',generator)
            path=work/'reduced'
            with path.open('w') as out:subprocess.run([generator,'--five','6','17'],stdout=out,check=True)
            pending=check_large(exe,path)
            if args.remaining:
                args.remaining.write_text(''.join(' '.join(map(str,(q,r,*s,*p)))+'\n' for q,r,s,p in pending))
            if pending:raise SystemExit(f'{len(pending)} size-independent tests remain.')
        else:
            controls(exe)
            donor_tables()
