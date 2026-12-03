"""Prove the difference-seven bound whenever at most five ordinary intervals separate the marks on one side."""
from collections import Counter
from functools import cache

import verify_tight_ring_height_one_two_marks as two
import verify_tight_ring_two_marks_eight as eight
from verify_tight_ring_disordered_peaks import extra_charts
from verify_tight_ring_eight_two_ended import reflected
from verify_tight_ring_middle_two_marks import first_stage,second_stage


def completions(cells,weight):
    remaining=weight-sum(x-1 for x in cells if x is not None)
    assert remaining>=0
    if None not in cells:
        if remaining==0:
            yield cells
        return
    i=cells.index(None)
    for extra in range(remaining+1):
        yield from completions(cells[:i]+(1+extra,)+cells[i+1:],weight)


@cache
def ordinary_order(parts):
    v=[]
    for k,a in parts:
        start=len(v)
        v.extend(start+x for x in two.prior.component(k,a))
    v=tuple(v)
    return min(v,reflected(v))


def covers(row,ends,prices):
    b,a,x,y,g,h,u,v=row
    gh,gt,hh,ht=ends
    if h<g:
        b,a,x,y,g,h,u,v=x,y,b,a,h,g,v,u
        gh,gt,hh,ht=hh,ht,gh,gt
    assert g<6
    if h<6 and 2*(4+g+h)+7<=20:
        return 'small'
    short=eight.known_gap(g,gh,gt,u)
    assert short is not None
    for widths in completions(short,u):
        fixed=((b,a),)+tuple((z,0) for z in widths)+((x,y),)
        for length in eight.representatives(h):
            ordinary=eight.known_gap(length,hh,ht,v)
            if ordinary is None:
                continue
            if not one_length(row,fixed,ordinary,h>=6,len(hh),len(ht),v,prices):
                return None
    return 'chart'


def one_length(row,fixed,widths,variable,head,tail,weight,prices):
    length=len(widths)
    positive=len(fixed)+2  # Each of the two marked components contributes one extra positive.
    m=positive+length
    for size in range(length%3,length+1,3):
        for left in range(size+1):
            right=size-left
            if variable and max(0,left-tail)+max(0,right-head)>length-head-tail:
                continue
            before,after=widths[length-left:],widths[:right]
            if None in before+after:
                continue
            excess=weight-sum(x-1 for x in before+after)
            if size==length and excess:
                continue
            parts=tuple((z,0) for z in before)+fixed+tuple((z,0) for z in after)
            q=positive+size
            order=ordinary_order(parts)
            turns=prices.get((q,order))
            if turns is None:
                continue
            k=len(order)-q
            charge=(3*turns-q*k if size==length else two.prior.overhead(m,q,k,turns,excess,0))
            if charge<=two.allowance(row,7):
                return True
    return False


def verify():
    two.prior.verify_line_bounds(two.prior.attach,two.prior.triple_charge)
    prices=extra_charts('close-seven')
    first=first_stage(7)
    short=[p for p in first if min(p[0][4:6])<6]
    visits,residual=second_stage(short,7)
    assert (len(first),len(short),visits,len(residual))==(738,54,2646,36)
    counts=Counter()
    for row,ends in residual:
        outcome=covers(row,ends,prices)
        if outcome:
            counts[outcome]+=1
            continue
        counts['refined']+=1
        g,h,u,v=row[4:]
        ah,at,bh,bt=ends
        assert min(g,h)==0 and max(g,h)==7
        if g>h:
            branches=((head,tail,bh,bt) for head,tail in two.extend(ah,at,u))
        else:
            branches=((ah,at,head,tail) for head,tail in two.extend(bh,bt,v))
        for refined in branches:
            counts['third']+=1
            assert covers(row,refined,prices)=='chart'
    print('Difference seven, gap from zero to five, second widths',visits,
          'final cases',len(residual),'decisions',dict(counts),flush=True)
    assert counts=={'small':14,'chart':18,'refined':4,'third':180}


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
