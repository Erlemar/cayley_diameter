"""Rectangle prices for a defect-six moving order and independently growing fixed gaps."""
from functools import lru_cache
from verify_eight_alternating_runs import cost
from wrapped4_runs import gather


def representative(width):
    return width if width<=1 else 2+(width-2)%3


def rectangle_route(p,g,donor,c,d,picked,cut,flip,defect=6):
    """Cut just after a fixed gap and keep each maximal moving interval intact."""
    m=len(p)
    source_names={}
    target_names={}
    widths={}
    for i in range(m):
        previous=(i-1)%m
        if not (g[previous] or g[p[previous]] or p[i]!=(p[previous]+1)%m):
            continue
        j=i
        length=1
        while not g[j] and not g[p[j]] and p[(j+1)%m]==(p[j]+1)%m:
            j=(j+1)%m
            length+=1
            assert length<=m
        source_names[i]=i
        target_names[p[i]]=i
        widths[i]=length

    source,target=[],[]
    chosen={2*m}
    for offset in range(m):
        i=(cut+1+offset)%m
        if i in source_names:
            source.append(i)
            if (p[i]-cut-1)%m>offset:
                chosen.add(i)
        if i in target_names:
            target.append(target_names[i])
        if not g[i]:
            continue
        if i==donor:
            widths[2*m]=c
            widths[2*m+1]=d
            pieces=(2*m+1,2*m) if flip else (2*m,2*m+1)
            for name in pieces:
                if widths[name]:
                    source.append(name)
                    target.append(name)
        else:
            name=m+i
            widths[name]=g[i]
            source.append(name)
            target.append(name)
            if i in picked:
                chosen.add(name)
    assert len(source)==len(target) and set(source)==set(target)
    first=gather(source,[t for t in target if t in chosen],widths)
    second=gather(target,[t for t in source if t not in chosen],widths)
    b=sum(widths[t] for t in source if t in chosen)
    n=sum(widths.values())
    assert sum(a*v for _,a,v in first+second)==b*(n-b)-defect
    excess=sum(cost(a,v) for _,a,v in first+second)
    return excess,(source,target,widths,n,b,first,second)


@lru_cache(maxsize=None)
def worst_excess(p,g,marked,b_residue,defect=6):
    gaps=[i for i,x in enumerate(g) if x]
    positive=sum(v>i for i,v in enumerate(p))
    worst=0
    for donor in gaps:
        others=[i for i in gaps if i!=donor]
        for subset in range(1<<len(others)):
            picked=tuple(i for k,i in enumerate(others) if subset>>k&1)
            residue=(b_residue-positive-sum(g[i] for i in picked))%3
            if donor in marked:
                pieces=[(c,d) for c in range(5) for d in range(5) if c+d and c%3==residue
                        and (c+d-g[donor])%3==0]
            else:
                pieces={(representative(c),representative(g[donor]-c))
                        for c in range(g[donor]+1) if c%3==residue}
            for c,d in pieces:
                price=min(rectangle_route(p,g,donor,c,d,picked,cut,flip,defect)[0]
                          for cut in gaps for flip in (False,True))
                worst=max(worst,price)
    return worst
