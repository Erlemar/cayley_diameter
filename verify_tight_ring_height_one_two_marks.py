"""Verify the two separated two-positive intervals at population difference eleven."""
from collections import Counter
from functools import cache
from itertools import product

import verify_tight_ring_two_surplus as prior
from verify_tight_ring_difference_twelve import circle
from verify_tight_ring_disordered_peaks import signed_allowance
from verify_tight_ring_height_one_three_positive import part


D=11


def weight(widths):
    return sum(widths)-len(widths)


@cache
def terminal(b,a,before,after):
    seq=(tuple(prior.component(i,0) for i in before)+(prior.component(b,a),)
         +tuple(prior.component(i,0) for i in after))
    q,k,c=part(seq,False)
    return q,k,3*c-q*k


@cache
def group(b,a,before,length,total,grows,end,estimator=terminal):
    """Worst charge for the marked interval and one outgoing ordinary gap."""
    first=length%3
    depth=min(length,first+3)
    quota=2+len(before)+length
    worst=-10**6
    for xs in prior.tails(total,0,depth,total+1):
        if grows:
            if depth+len(end)<=length and weight(xs)+weight(end)>total:
                continue
        else:
            overlap=max(0,depth+len(end)-length)
            if overlap and xs[-overlap:]!=end[:overlap]:
                continue
            used=weight(xs)+weight(end)-weight(end[:overlap])
            if used>total or (depth+len(end)>=length and used!=total):
                continue
        best=10**6
        for t in range(first,depth+1,3):
            remaining=total-weight(xs[:t])
            if not grows and t==length and remaining:
                continue
            q,k,charge=estimator(b,a,before,xs[:t])
            c=(charge+q*k)//3
            best=min(best,prior.overhead(quota,q,k,c,remaining,0))
        worst=max(worst,best)
    return worst


def reflected_case(row):
    b,a,x,y,g,h,u,v=row
    return b,b+1-a,x,x+1-y,h,g,v,u


def allowance(row,d=D):
    return signed_allowance(4+row[4]+row[5],d,False,False)


def charge(row,end1,end2,send1,send2,estimator=terminal):
    b,a,x,y,g,h,u,v=row
    front1=end1[-send1:] if send1 else ()
    front2=end2[-send2:] if send2 else ()
    stay1=end1[:-send1] if send1 else end1
    stay2=end2[:-send2] if send2 else end2
    one=group(b,a,front2,g-send1,u-weight(front1),g>=6,stay1,estimator)
    two=group(x,y,front1,h-send2,v-weight(front2),h>=6,stay2,estimator)
    q1=2+send2+g-send1
    q2=2+send1+h-send2
    k1=b+sum(front2)+g-send1+u-weight(front1)
    k2=x+sum(front1)+h-send2+v-weight(front2)
    return one+two+prior.error(q1,k2)+prior.error(q2,k1)


def coarse(d=D,estimator=terminal):
    unresolved=[]
    count=0
    for b in range(1,d+4):
        for a in range(1,b+1):
            for x in range(1,d+5-b):
                for y in range(1,x+1):
                    if (b,a)>(x,y):
                        continue
                    w=d+4-b-x
                    for u in range(w+1):
                        v=w-u
                        for g,h in product(range(12),repeat=2):
                            if (not g and u) or (not h and v):
                                continue
                            row=(b,a,x,y,g,h,u,v)
                            count+=1
                            if min(charge(row,(),(),0,0,estimator),
                                   charge(reflected_case(row),(),(),0,0,estimator))>allowance(row,d):
                                unresolved.append(row)
    assert (count,len(unresolved))=={5:(54136,6290),6:(86886,7391),7:(133496,4629),
                                     8:(198575,3513),9:(286468,1491),10:(403403,621),11:(555296,942)}[d]
    return unresolved


def ends(g,w):
    if not g:
        return [()]
    return [(1+i,) for i in range(w+1) if g>1 or i==w]


def failed_ends(row,d=D,estimator=terminal):
    _,_,_,_,g,h,u,v=row
    failed=[]
    for A,B in product(ends(g,u),ends(h,v)):
        cost=min(charge(row,A,B,i,j,estimator) for i in range(len(A)+1) for j in range(len(B)+1))
        if cost>allowance(row,d):
            failed.append((A,B))
    return failed


def compatible(length,w,start,end):
    if length==1:
        return start==end
    if length>=2:
        known=weight(start+end)
        return known<=w and (length!=2 or known==w)
    return not start and not end


def both_ends(rows,d=D,estimator=terminal):
    out=[]
    counts=Counter()
    for row in rows:
        _,_,_,_,g,h,u,v=row
        right=failed_ends(row,d,estimator)
        if not right:
            counts['forward']+=1
            continue
        reverse=failed_ends(reflected_case(row),d,estimator)
        if not reverse:
            counts['reflected']+=1
            continue
        matches=[(AL,A,BL,B) for A,B in right for BL,AL in reverse
                 if compatible(g,u,AL,A) and compatible(h,v,BL,B)]
        counts['remaining' if matches else 'incompatible']+=1
        out.extend((row,ends) for ends in matches)
    expected,total=({5:({'forward':3839,'reflected':410,'remaining':2016,'incompatible':25},15525),
                     6:({'forward':4795,'reflected':371,'remaining':2215,'incompatible':10},20062),
                     7:({'forward':3780,'reflected':175,'remaining':662,'incompatible':12},4438),
                     8:({'forward':3092,'reflected':90,'remaining':329,'incompatible':2},1380),
                     9:({'forward':1446,'reflected':9,'remaining':36},82),
                     10:({'forward':619,'remaining':2},2),
                     11:({'forward':875,'reflected':57,'remaining':10},18)})[d]
    assert counts==expected and len(out)==total
    return out


def middle(first,last,length,w):
    for take in range(len(first)+1):
        for give in range(len(last)+1):
            size=length-take-give
            if size<0 or size%3:
                continue
            left=first[:take]
            right=last[-give:] if give else ()
            remaining=w-weight(left+right)
            if remaining<0 or (not size and remaining):
                continue
            charge=3*prior.line_charge(remaining,0,(size//3)%2) if size else 0
            yield left,right,(size,size+remaining,charge)


def four(row,ends,g,h,estimator=terminal):
    b,a,x,y,_,_,u,v=row
    AH,AT,BH,BT=ends
    return min(circle((estimator(b,a,br,al),amid,estimator(x,y,ar,bl),bmid))
               for al,ar,amid in middle(AH,AT,g,u)
               for bl,br,bmid in middle(BH,BT,h,v))


def both_four(row,ends):
    _,_,_,_,g,h,_,_=row
    AH,AT,BH,BT=ends
    other=(BT[::-1],BH[::-1],AT[::-1],AH[::-1])
    return max(min(four(row,ends,G,H),four(reflected_case(row),other,H,G))
               for G in ((g,g+6) if g>=6 else (g,))
               for H in ((h,h+6) if h>=6 else (h,)))


def extend(first,last,w):
    remaining=w-weight(first+last)
    for a in range(remaining+1):
        for b in range(remaining-a+1):
            yield first+(1+a,),(1+b,)+last


def main():
    prior.verify_line_bounds(prior.attach,prior.triple_charge)
    rows=both_ends(coarse())
    left=[(row,ends) for row,ends in rows if both_four(row,ends)>allowance(row)]
    assert len(left)==4
    checks=[]
    for row,(AH,AT,BH,BT) in left:
        assert min(row[4],row[5])>=6
        for ah,at in extend(AH,AT,row[6]):
            for bh,bt in extend(BH,BT,row[7]):
                c=both_four(row,(ah,at,bh,bt))
                assert c<=allowance(row)
                checks.append(c)
    assert len(checks)==22 and max(checks)==31
    print('Two height-one marked intervals at difference eleven, 555296 descriptions,',
          '942 coarse exceptions, 18 compatible end layouts, 4 final layouts,',
          '22 extended cases, maximum final charge 31, open 0.',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
