"""Prove the remaining two-mark cases at difference five through m=12 and difference six through m=13."""
from argparse import ArgumentParser
from collections import Counter

from verify_tight_ring_disordered_peaks import extra_charts
from verify_tight_ring_middle_two_marks import EXPECTED,first_stage,second_stage,two
from verify_tight_ring_two_marks_close_seven import completions,eight,ordinary_order


def canonical(parts):
    dual=tuple((k,k+1-a if a else 0) for k,a in reversed(parts))
    # Both cuts are free edges. Only the two starts preceding marked components are needed.
    return min(order[i:]+order[:i] for order in (parts,dual)
               for i,(_,a) in enumerate(order) if a)


def verify(d):
    max_m,expected_checks,expected_orders={
        5:(12,{12:56},{12:14}),
        6:(13,{10:50,11:234,13:108},{10:13,11:61,13:30}),
    }[d]
    prices=extra_charts('middle-two-finite')
    initial=first_stage(d)
    visits,remaining=second_stage([p for p in initial if min(p[0][4:6])<6],d)
    assert (visits,len(remaining))==EXPECTED[d][3:]
    # Two gaps of length six require m>=16, above both ranges.
    keys=set()
    checked=Counter()
    for (b,a,x,y,g,h,u,v),ends in remaining:
        ah,at,bh,bt=ends
        for G in (range(g,max_m-3,6) if g>=6 else (g,)):
            for H in (range(h,max_m-3,6) if h>=6 else (h,)):
                m=4+G+H
                n=2*m+d
                if m>max_m or n<=20:
                    continue
                one=eight.known_gap(G,ah,at,u)
                other=eight.known_gap(H,bh,bt,v)
                if one is None or other is None:
                    continue
                for p in completions(one,u):
                    for r in completions(other,v):
                        parts=((b,a),)+tuple((z,0) for z in p)+((x,y),)+tuple((z,0) for z in r)
                        key=(m,ordinary_order(canonical(parts)))
                        assert len(key[1])==n and prices[key]<=(n*n+15)//12
                        keys.add(key)
                        checked[m]+=1
    orders=Counter(q for q,_ in keys)
    assert checked==expected_checks and orders==expected_orders
    print('Difference',d,'through m',max_m,'labeled width assignments',dict(sorted(checked.items())),
          'literal charts',dict(sorted(orders.items())),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--difference',type=int,choices=(5,6))
    args=ap.parse_args()
    two.prior.verify_line_bounds(two.prior.attach,two.prior.triple_charge)
    for d in ([args.difference] if args.difference else (5,6)):
        verify(d)
