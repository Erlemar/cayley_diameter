"""Balanced endpoints of the packet bound on several independently growing fixed gaps."""
from itertools import product
from verify_seven_mobile_diameter import distributions


def nine_singleton_ceiling(row):
    """Apply the refined nine-run excess at each size of this gap family."""
    fixed,q,m,*tail=map(int,row.split())
    p=tail[:m];cuts=tail[m:m+fixed];code,c,d,score=tail[m+fixed:]
    starts=[0]+[i for i in range(1,m) if p[i]!=p[i-1]+1 or i in cuts or p[i] in cuts]
    widths=[b-a for a,b in zip(starts,starts[1:]+[m])]
    assert len(widths)+fixed==9
    units=widths.count(1)+sum(((code>>(3*i))&3)==0 for i in range(fixed-1))
    any_donor=(28,32,36,42,44,44,38,30,24)
    unit_donor=(28,32,36,40,44,42,38,30,24)
    cap=(unit_donor if c+d==1 else any_donor)[units]
    return row.rsplit(None,1)[0]+' '+str(min(cap,score))


def seeds(row,pair_requests=False,imbalance_bound=None):
    fixed,q,m,*tail=map(int,row.split())
    p=tuple(tail[:m]); cuts=tuple(tail[m:m+fixed]); code,c,d,score=tail[m+fixed:]
    assert sorted(p)==list(range(m)) and cuts[-1]==m and cuts==tuple(sorted(set(cuts)))
    gaps=tuple(1+((code>>(3*i))&3) for i in range(fixed-1))
    colors=tuple(bool(code&(4<<(3*i))) for i in range(fixed-1))+(True,False)
    base=(*gaps,c,d)
    variable=tuple(w>1 and (i>=fixed-1 or c>1 or d>1) for i,w in enumerate(base))
    left=tuple(v and col for v,col in zip(variable,colors));right=tuple(v and not col for v,col in zip(variable,colors))
    marked=tuple(sorted({cuts[min(i,fixed-1)]-1 for i,v in enumerate(variable) if v})) if any(left) and any(right) else ()
    if pair_requests:
        marked=tuple(sorted({tuple(sorted((cuts[min(i,fixed-1)]-1,cuts[min(j,fixed-1)]-1)))
                             for i,u in enumerate(left) if u for j,v in enumerate(right) if v}))
    original=m+sum(base); b0=sum(i<v for i,v in enumerate(p))+sum(w for w,col in zip(base,colors) if col)
    if imbalance_bound is None:imbalance_bound=12 if fixed==4 else 10
    limit=max(26-original,imbalance_bound+abs(2*b0-original),0)//3
    for a,h in product(range(limit+1),repeat=2):
        n=original+3*(a+h); b=b0+3*a
        if n<21 or (n>26 and a and h) or q+(2*b-n)**2//4+4>=score: continue
        for plus in distributions(left,a):
            for minus in distributions(right,h):
                parts=[w+3*(x+y) for w,x,y in zip(base,plus,minus)]
                g=[0]*m
                for j,w in zip(cuts,(*parts[:-2],sum(parts[-2:]))):g[j-1]=w
                yield p,tuple(g),b,marked


def admissible_pairs(board,b,cuts,pairs,word):
    from wrapped4_growth import all_cut_bounds,envelope
    n=len(board)
    if len(word)>(n*n//4+4)//3:return None
    bounds=all_cut_bounds(envelope(n,word))
    forward=[next((s for s in gap if bounds[s][1]<=s+b),None) for gap in cuts]
    backward=[next((s for s in gap if bounds[s][0]>=s+b-n),None) for gap in cuts]
    answer=[]
    for i,j in pairs:
        if forward[i] is None or backward[j] is None:i,j=j,i
        if forward[i] is None or backward[j] is None:return None
        answer.append(((forward[i],1),(backward[j],-1)))
    return answer


def verify_paired_word(p,g,b,pairs,word):
    from verify_eight_four_cycle_growth import weighted_layout
    from verify_five_run_steps import replay
    from wrapped4_growth import inflated_permutation,inflate_word
    board,cuts=weighted_layout(p,(1,)*len(p),g,b)
    replay(board,word)
    options=admissible_pairs(board,b,cuts,pairs,word)
    assert options is not None
    if not options:return 0
    enlarged=list(g);packets=[]
    for (i,j),chosen in zip((*pairs,pairs[0]),(*options,options[0])):
        enlarged[i]+=3;enlarged[j]+=3;packets.extend(chosen)
    h=len(packets)//2;n=len(board)
    actual=inflated_permutation(board,b,packets)
    expected,_=weighted_layout(p,(1,)*len(p),enlarged,b+3*h)
    assert any(all((expected[(i+s)%len(actual)]-s)%len(actual)==v for i,v in enumerate(actual)) for s in range(len(actual)))
    grown=inflate_word(n,b,word,packets)
    assert len(grown)-len(word)==h*(n+3*h)
    replay(actual,grown)
    return len(grown)
