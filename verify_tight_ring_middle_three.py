"""Check the ordered three-positive interval at the remaining population differences."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import product

from verify_tight_ring_disordered_peaks import extra_charts
from verify_tight_ring_eight_two_ended import compatible_ends, reflected
from verify_tight_ring_height_one_three_positive import accepts, one_ended, prior, single


HISTORICAL=('three-eight','three-nine','three-ten','three-eleven',8,'ordered-eight',
            9,10,'ordered-ten','ordered-nine',11)


@cache
def terminal_key(k,a,b,left,right):
    pieces=([prior.component(x,0) for x in left]+[single(k,a,b)]+
            [prior.component(x,0) for x in right])
    v=[]
    for tile in pieces:
        at=len(v)
        v.extend(at+x for x in tile)
    v=tuple(v)
    return 3+len(left)+len(right),min(v,reflected(v))


def terminal_fits(m,k,a,b,limit,cells,h,weight,prices):
    n=len(cells)
    if all(x is not None for x in cells) or sum(x-1 for x in cells if x is not None)==weight:
        cells=tuple(x or 1 for x in cells)
    for length in range(n%3,n+1,3):
        for left in range(length+1):
            right=length-left
            if n>2*h and max(0,left-h)+max(0,right-h)>n-2*h:
                continue
            before,after=cells[n-left:],cells[:right]
            if None in before+after:
                continue
            w=weight-sum(x-1 for x in before+after)
            if w<0 or (length==n and w):
                continue
            key=terminal_key(k,a,b,tuple(before),tuple(after))
            if key not in prices:
                continue
            q,order=key
            neg=len(order)-q
            turns=prices[key]
            bound=(3*turns-q*neg if length==n else prior.overhead(m,q,neg,turns,w,0))
            if bound<=limit:
                return True
    return False


def refinements(cells,h,weight):
    """Extend both observed ends by one and account for every longer residue representative."""
    n=len(cells)
    assert n>2*h
    right,left=cells[:h],cells[n-h:]
    assert None not in right+left
    for new_n in range(n,2*(h+1)+7,6):
        new=list(right)+[None]*(new_n-2*h)+list(left)
        exposed=sorted({h,new_n-h-1})
        remaining=weight-sum(x-1 for x in right+left)
        for extra in product(range(remaining+1),repeat=len(exposed)):
            if sum(extra)>remaining or (new_n==2*h+len(exposed) and sum(extra)!=remaining):
                continue
            for i,t in zip(exposed,extra):
                new[i]=1+t
            yield tuple(new)


CASES={
    5:(4,[29,284,324,74,79,40],6993,275),
    6:(4,[65,154,488,148,347,197],11372,444),
    7:(0,[141,173,327,301,405,710],7494,39),
}


def verify(d,phases):
    max_depth,expected_initial,expected_pairs,expected_residual=CASES[d]
    prices=extra_charts('middle-'+str(d))
    ends=one_ended(d)
    initial=[sum(len(s) for key,s in ends.items() if key[0]==m) for m in range(6,12)]
    assert initial==expected_initial
    stages=Counter()
    pending=[]
    def visit(m,k,a,b,limit,cells,h,depth):
        flank=phases.get((d,m,k,a,b))
        if terminal_fits(m,k,a,b,limit,cells,h,d+3-k,prices):
            stages[depth,'priced']+=1
        elif (flank and len(cells)>=2*flank and cells[:flank]==(1,)*flank
              and cells[-flank:]==(1,)*flank):
            stages[depth,'joint phase']+=1
        elif depth>=max_depth or len(cells)<=2*h:
            pending.append((m,k,a,b,limit,cells,h))
        else:
            stages[depth,'refined']+=1
            for new in refinements(cells,h,d+3-k):
                visit(m,k,a,b,limit,new,h+1,depth+1)
    pairs=residual=0
    for (m,k,a,b,limit),right in ends.items():
        left=ends.get((m,k,k+2-b,k+2-a,limit),())
        h=len(next(iter(right)))
        for slots in range(m-3,2*h+7,6):
            for cells,used in compatible_ends(right,left,slots,d+3-k):
                pairs+=1
                if accepts(m,d,single(k,a,b),h,cells,used,limit,HISTORICAL):
                    continue
                residual+=1
                visit(m,k,a,b,limit,tuple(cells),h,0)
    assert (pairs,residual)==(expected_pairs,expected_residual)
    print('Difference, end counts, compatible pairs, additional cases',d,initial,pairs,residual)
    print('Chart and refinement counts',sorted(stages.items()),'remaining',len(pending),flush=True)
    assert not pending,pending[:5]


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--difference',type=int,choices=tuple(CASES))
    args=ap.parse_args()
    from verify_tight_ring_middle_phases import certified
    prior.verify_line_bounds(prior.attach,prior.triple_charge)
    assert prior.line_charge(0,0,0)==0
    phases=certified() if args.difference!=7 else {}
    for difference in ([args.difference] if args.difference else CASES):
        verify(difference,phases)
