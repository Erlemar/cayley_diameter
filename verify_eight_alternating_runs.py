"""Check the four fixed gaps of an eight-run canonical rotation chart."""
from itertools import permutations, product
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_five_run_steps import replay
from verify_twentyone_adjacent_layers import build
from wrapped4_general import shifted, undo
from wrapped4_runs import gather, rectangle


def cost(a,b):
    z=a*b%3
    return 2*z+6*(min(a,b)==1 and z>0)+6*(a*b==1)


def defect(dest,w):
    starts=[sum(w[:i]) for i in range(4)]
    value=sum(w[i]*abs(starts[d]-starts[i]) for i,d in enumerate(dest))
    value-=sum(w[i]*w[j] for i in range(4) for j in range(i+1,4) if dest[i]>dest[j])
    if all(dest[dest[i]]==i for i in range(4)):
        a,b=(w[i] for i in range(4) if i<dest[i])
        expected=a*a+b*b+2*a*b*(dest[0]==2 and dest[1]==3)
    else:
        assert len(set(w))==1
        expected=3*w[0]**2
    assert value==expected
    return value


def route(dest,w,gaps,c,d,picked,cut,flip):
    lengths={2*i:w[i] for i in range(4)}
    lengths.update({2*i+1:length for i,length in enumerate(gaps)})
    lengths.update({7:c,8:d})
    src=[]; target=[]; selected={7}
    for j in range(4):
        i=(j+cut)%4
        src.append(2*i); target.append(2*dest.index(i))
        if (dest[i]-cut)%4>j: selected.add(2*i)
        after=[2*i+1] if i<3 else ([8,7] if flip else [7,8])
        src.extend(after); target.extend(after)
        if i<3 and picked>>i&1: selected.add(2*i+1)
    src=[v for v in src if lengths[v]]
    target=[v for v in target if lengths[v]]
    first=gather(src,[v for v in target if v in selected],lengths)
    second=gather(target,[v for v in src if v not in selected],lengths)
    n=sum(lengths.values()); b=sum(lengths[v] for v in selected)
    assert sum(a*k for _,a,k in first+second)==b*(n-b)-defect(dest,w)
    value=sum(cost(a,k) for _,a,k in first+second)
    return value,(src,target,lengths,n,b,first,second)


def physical(data,excess):
    src,target,lengths,n,b,first,second=data
    start={v:sum(lengths[u] for u in target[:i]) for i,v in enumerate(target)}
    p=[(start[v]+j+b)%n for v in src for j in range(lengths[v])]
    one=[mv for i,a,k in first for mv in rectangle(a,k,i)]
    two=[mv for i,a,k in second for mv in rectangle(a,k,i)]
    word=one+list(shifted(undo(two),b,n))
    assert 3*len(word)==sum(a*k for _,a,k in first+second)+excess
    replay(p,word)
    return len(word)


def main():
    with TemporaryDirectory() as temp:
        program=Path(temp)/'four-gaps'
        build(Path(__file__).with_suffix('.cpp'),program)
        lines=subprocess.check_output([str(program)],text=True).splitlines()
    rows={tuple(map(int,s.split()[:8])):int(s.split()[8]) for s in lines}
    assert len(rows)==len(lines)==72
    totals=[]; residual=[]; imbalances=[]; words=turns=0
    rng=Random(691)
    norm=lambda x:x if x==1 else 2+(x-2)%3
    for dest in permutations(range(4)):
        if any(i==v for i,v in enumerate(dest)): continue
        missing=[]
        for w in product(range(1,11),repeat=4):
            if any(w[i]!=w[j] for i,j in enumerate(dest)): continue
            price=rows[(*dest,*map(norm,w))]
            q=defect(dest,w)
            if sum(w)>6 and q>5 and price>q+4:
                missing.append((w,q))
                imbalances.extend((q+e*e//4,e) for e in range(18) if q+e*e//4+4<price)
        totals.append(len(missing)); residual.extend((dest,w,q) for w,q in missing)
    for key,worst in rows.items():
        dest,base=key[:4],key[4:]
        for t in range(8):
            scale={}
            for i in range(4):
                if i in scale: continue
                j=i; extra=3*rng.randrange(3) if base[i]>1 else 0
                while j not in scale: scale[j]=base[j]+extra; j=dest[j]
            w=tuple(scale[i] for i in range(4))
            gaps=tuple(rng.randint(1,8) for _ in range(3))
            c,d=rng.randint(0,6),rng.randint(0,6)
            if not c+d: d=1
            options=[route(dest,w,gaps,c,d,t,k,flip) for k in range(4) for flip in (0,1)]
            price,data=min(options,key=lambda pair:pair[0])
            assert price<=worst
            if data[3]>=12:
                turns+=physical(data,price); words+=1
    assert totals==[18,1,1,1,11,1,1,1,17] and len(imbalances)==401
    assert max(q for _,_,q in residual)==37 and max(rows.values())==62
    assert max(j for j,_ in imbalances)==45 and max(e for _,e in imbalances)==11
    assert all(w==(2,2,2,2) for p,w,q in residual if any(p[p[i]]!=i for i in range(4)))
    print('Four-gap charts',len(rows),'remaining width assignments by derangement',*totals)
    print('Largest remaining defect',max(q for _,_,q in residual),'physical words',words,'turns',turns)


if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions.')
    main()
