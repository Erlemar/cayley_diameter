"""Certify two marked height-one intervals at population difference eight."""
from collections import Counter
from functools import cache
from gzip import decompress

import verify_tight_ring_height_one_two_marks as two
import verify_tight_ring_two_marks_ten as ten
from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_eight_two_ended import reflected
from verify_tight_ring_disordered_peaks import HERE, SUPPLEMENTS, extra_charts
from verify_tight_ring_ordered_tiles import physical, shifted


def check_reversed_charts():
    group='three-nine'
    prices=extra_charts(group)
    for line in decompress((HERE/SUPPLEMENTS[group][0]).read_bytes()).decode().splitlines():
        header,front,back=line.split('|')
        q,*v=map(int,header.split())
        n=len(v)
        def reverse_word(word):
            return [n-2-g if g>0 else -(n-2+g) for g in reversed(list(map(int,word.split())))]
        moves=reverse_word(back)+list(shifted(reverse_word(front),q,n))
        assert len(moves)==prices[q,tuple(v)]
        physical([(x+q)%n for x in reflected(tuple(v))],moves)


@cache
def reversible_part(seq):
    # In a two-part chart B v A = R_{-q}, reversal of the line and inversion
    # interchange its two paid factors and preserve q. Restored guards reflect
    # with the host interval. The two orientations may be chosen per part.
    dual=tuple(reflected(atom) for atom in reversed(seq))
    q,k,c=ten.part(seq,False)
    c=min(c,ten.part(dual,False)[2])
    for oriented in (seq,dual):
        keys=tuple((len(z)-1,0) if sum(j<x for j,x in enumerate(z))==1
                   else (len(z)-2,z[0]) for z in oriented)
        assert tuple(two.prior.component(b,a) for b,a in keys)==oriented
        c=min(c,two.prior.choice(keys)[0])
    for i in range(1,len(seq)):
        a,b,left=reversible_part(seq[:i])
        x,y,right=reversible_part(seq[i:])
        c=min(c,left+right+rectangle_cost(a,y)+rectangle_cost(b,x))
    return q,k,c


@cache
def marked(b,a,before,after):
    atoms=tuple((z,0) for z in before)+((b,a),)+tuple((z,0) for z in after)
    q,k,c=reversible_part(tuple(two.prior.component(x,j) for x,j in atoms))
    return q,k,3*c-q*k


def known_gap(length,first,last,weight):
    cells=[None]*length
    for values,start in ((first,0),(last,length-len(last))):
        if start<0 or start+len(values)>length:
            return None
        for j,value in enumerate(values,start):
            if cells[j] is not None and cells[j]!=value:
                return None
            cells[j]=value
    rem=weight-sum(x-1 for x in cells if x is not None)
    if rem<0 or (None not in cells and rem):
        return None
    return tuple(x or 1 for x in cells) if rem==0 else tuple(cells)


@cache
def outgoing(b,a,before,gap,weight):
    length=len(gap)
    reach=min(length,length%3+3)
    remaining=weight-sum(x-1 for x in gap if x is not None)

    def prefixes(i,rem,prefix):
        if i==reach:
            if not rem or None in gap[reach:]:
                yield prefix
        elif gap[i] is not None:
            yield from prefixes(i+1,rem,prefix+(gap[i],))
        else:
            for x in range(rem+1):
                yield from prefixes(i+1,rem-x,prefix+(1+x,))

    worst=-10**6
    for widths in prefixes(0,remaining,()):
        costs=[]
        for take in range(length%3,reach+1,3):
            q,k,charge=marked(b,a,before,widths[:take])
            if length==take:
                costs.append(charge)
            else:
                turns=(charge+q*k)//3
                costs.append(two.prior.overhead(2+len(before)+length,q,k,turns,
                                                weight-two.weight(widths[:take]),0))
        worst=max(worst,min(costs))
    assert worst>-10**6
    return worst


def transfers(gap):
    known=0
    for x in reversed(gap):
        if x is None or known==5:
            break
        known+=1
    return range(known+1)


def split(row,A,B,difference=8):
    b,a,x,y,_,_,u,v=row
    for i in transfers(A):
        for j in transfers(B):
            ae=A[len(A)-i:]
            be=B[len(B)-j:]
            wa=u-two.weight(ae)
            wb=v-two.weight(be)
            g=len(A)-i
            h=len(B)-j
            charge=outgoing(b,a,be,A[:g],wa)+outgoing(x,y,ae,B[:h],wb)
            charge+=two.prior.error(2+j+g,x+sum(ae)+h+wb)
            charge+=two.prior.error(2+i+h,b+sum(be)+g+wa)
            if charge<=two.allowance(row,difference):
                return True
    return False


def four(row,ends,g,h):
    b,a,x,y,_,_,u,v=row
    AH,AT,BH,BT=ends
    return min((two.circle((marked(b,a,br,al),amid,marked(x,y,ar,bl),bmid))
                for al,ar,amid in two.middle(AH,AT,g,u)
                for bl,br,bmid in two.middle(BH,BT,h,v)),default=10**6)


def representatives(g):
    return (g,g+6) if g>=6 else (g,)


def covers(row,ends,difference=8):
    b,a,x,y,g,h,u,v=row
    AH,AT,BH,BT=ends
    dual=two.reflected_case(row)
    reverse=(BT[::-1],BH[::-1],AT[::-1],AH[::-1])
    for G in representatives(g):
        A=known_gap(G,AH,AT,u)
        if A is None:
            continue
        for H in representatives(h):
            B=known_gap(H,BH,BT,v)
            if B is None or split(row,A,B,difference) or split(dual,B[::-1],A[::-1],difference):
                continue
            if min(four(row,ends,G,H),four(dual,reverse,H,G))>two.allowance(row,difference):
                return False
    return True


def second_ends(length,w,A,B):
    if length<2:
        yield A,B
    elif length==2:
        yield A+B,A+B
    elif length==3:
        middle=1+w-two.weight(A+B)
        assert middle>=1
        yield A+(middle,),(middle,)+B
    else:
        yield from ten.next_ends(length,w,A,B)


def third_ends(length,w,A,B):
    if length<=1:
        yield A,B
    else:
        assert length>=6 and len(A)==len(B)==2
        yield from two.extend(A,B,w)


def refinements(row,ends,generate):
    A,B,C,E=ends
    g,h,u,v=row[4:]
    for ah,at in generate(g,u,A,B):
        for bh,bt in generate(h,v,C,E):
            yield ah,at,bh,bt


def single_between(row,ends,difference=8):
    b,a,x,y,g,h,u,v=row
    AH,AT,BH,BT=ends
    if h==1 and g!=1:
        return single_between((x,y,b,a,h,g,v,u),(BH,BT,AH,AT),difference)
    if g!=1:
        return False
    assert AH==AT and len(AH)==1
    ordinary=lambda widths: tuple(two.prior.component(z,0) for z in widths)
    marks=(two.prior.component(b,a),)+ordinary(AH)+(two.prior.component(x,y),)
    for H in representatives(h):
        best=10**6
        for right,left,bulk in two.middle(BH,BT,H,v):
            for i in range(len(left)+1):
                for j in range(len(right)+1):
                    core=ordinary(left[i:])+marks+ordinary(right[:j])
                    price=two.circle((ten.piece(core),ten.piece(ordinary(right[j:])),
                                      bulk,ten.piece(ordinary(left[:i]))))
                    best=min(best,price)
        if best>two.allowance(row,difference):
            return False
    return True


def main():
    check_reversed_charts()
    two.prior.verify_line_bounds(two.prior.attach,two.prior.triple_charge)
    rows=two.both_ends(two.coarse(8,ten.marked),8,ten.marked)
    budget=lambda row: two.allowance(row,8)
    left=[(r,e) for r,e in rows if ten.worst_layout(r,e)>budget(r)]
    pending=[(r,e) for r,e in left if not covers(r,e)]
    assert (len(rows),len(left),len(pending))==(1380,887,210)
    first_count=0
    exceptions=[]
    for r,e in pending:
        for ends in refinements(r,e,second_ends):
            first_count+=1
            if ten.worst_layout(r,ends)>budget(r) and not covers(r,ends):
                exceptions.append((r,ends))
    assert (first_count,len(exceptions))==(50091,28)
    counts=Counter()
    for row,ends in exceptions:
        g,h=row[4:6]
        if max(g,h)<6 and 2*(4+g+h)+8<=20:
            counts['finite']+=1
        elif single_between(row,ends):
            counts['joined']+=1
        else:
            for new_ends in refinements(row,ends,third_ends):
                counts['third']+=1
                assert (ten.worst_layout(row,new_ends)<=budget(row) or covers(row,new_ends)
                        or single_between(row,new_ends))
    assert counts=={'finite':8,'joined':8,'third':3810}
    print('Two marked intervals at difference eight, 198575 descriptions, 3513 coarse cases,',
          '1380 compatible layouts, 50091 second and 3810 third refinements, open 0.',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
