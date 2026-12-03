"""Prove the two separated two-positive cases at population differences nine and ten."""
from argparse import ArgumentParser
from functools import cache

import verify_tight_ring_height_one_two_marks as two
from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_height_one_three_positive import part

@cache
def one_part(atoms):
    """Combine the earlier one-extra-crossing charts with the general interval prices."""
    seq=tuple(two.prior.component(k,j) for k,j in atoms)
    q,k,c=part(seq,False)
    c=min(c,two.prior.choice(atoms)[0])
    for i in range(1,len(atoms)):
        a,b,left=one_part(atoms[:i])
        x,y,right=one_part(atoms[i:])
        c=min(c,left+right+rectangle_cost(a,y)+rectangle_cost(b,x))
    return q,k,c


@cache
def marked(b,a,before,after):
    atoms=tuple((u,0) for u in before)+((b,a),)+tuple((u,0) for u in after)
    q,k,c=one_part(atoms)
    return q,k,3*c-q*k


@cache
def piece(seq):
    if not seq:
        return (0,0,0)
    q,k,c=part(seq,False)
    return q,k,3*c-q*k


def consecutive(b,a,x,y,head,tail,length,weight):
    marks=(two.prior.component(b,a),two.prior.component(x,y))
    score=10**6
    ordinary=lambda widths: tuple(two.prior.component(z,0) for z in widths)
    for right,left,bulk in two.middle(head,tail,length,weight):
        for i in range(len(left)+1):
            for j in range(len(right)+1):
                core=ordinary(left[i:])+marks+ordinary(right[:j])
                bound=two.circle((piece(core),piece(ordinary(right[j:])),bulk,piece(ordinary(left[:i]))))
                score=min(score,bound)
    return score


def layout(row,ends,G,H):
    b,a,x,y,g,h,u,v=row
    AH,AT,BH,BT=ends
    prices=[two.circle((marked(b,a,br,al),amid,marked(x,y,ar,bl),bmid))
            for al,ar,amid in two.middle(AH,AT,G,u)
            for bl,br,bmid in two.middle(BH,BT,H,v)]
    if not G:
        prices.append(consecutive(b,a,x,y,BH,BT,H,v))
    if not H:
        prices.append(consecutive(x,y,b,a,AH,AT,G,u))
    return min(prices,default=10**6)


def worst_layout(row,ends):
    A,B,C,E=ends
    other=(E[::-1],C[::-1],B[::-1],A[::-1])
    g,h=row[4:6]
    return max(min(layout(row,ends,G,H),layout(two.reflected_case(row),other,H,G))
               for G in ((g,g+6) if g>=6 else (g,))
               for H in ((h,h+6) if h>=6 else (h,)))


def next_ends(length,weight,first,last):
    # All residual gaps have at least four sites. Four exposed widths cover a
    # length-four gap exactly. Longer representatives may have an interior.
    assert length>=4 and len(first)==len(last)==1
    for a,b in two.extend(first,last,weight):
        if length>4 or two.weight(a+b)==weight:
            yield a,b


def main(d=10):
    two.prior.verify_line_bounds(two.prior.attach,two.prior.triple_charge)
    rows=two.both_ends(two.coarse(d,marked),d,marked)
    pending=[]
    for row,ends in rows:
        worst=worst_layout(row,ends)
        if d==10:
            print('Final marked layout',row,ends,'charge',worst,'allowance',two.allowance(row,d),flush=True)
        if worst>two.allowance(row,d):
            pending.append((row,ends))
    if d==10:
        assert len(rows)==2 and not pending
        print('Difference ten, two separate marks, 403403 layouts, 621 coarse exceptions,',
              'two compatible endpoint layouts, open 0.',flush=True)
        return
    assert len(rows)==82 and len(pending)==13
    charges=[]
    for row,(A,B,C,E) in pending:
        g,h,u,v=row[4:]
        assert two.allowance(row,d)==25
        for ah,at in next_ends(g,u,A,B):
            for bh,bt in next_ends(h,v,C,E):
                charges.append(worst_layout(row,(ah,at,bh,bt)))
    assert len(charges)==3909 and max(charges)==20
    print('Difference nine, two separate marks, 286468 layouts, 1491 coarse exceptions,',
          '82 compatible endpoints, 13 final layouts, 3909 refinements, worst charge 20, open 0.',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--difference',type=int,choices=(9,10),default=10)
    main(parser.parse_args().difference)
