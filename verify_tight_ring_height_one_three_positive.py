"""Verify the height-one three-positive interval at population differences eight through eleven."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
from itertools import combinations

import verify_tight_ring_two_surplus as prior
import verify_tight_ring_two_surplus_gaps as gaps
from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_difference_four_jobs import DIGEST as FOUR_DIGEST
from verify_tight_ring_difference_twelve import ordered_price
from verify_tight_ring_disordered_peaks import chart, extra_charts, signed_allowance
from verify_tight_ring_eight_two_ended import compatible_ends, reflected


@cache
def local_charts():
    prices={}
    for d in range(5):
        atoms=gaps.atoms(d)
        digest=gaps.CLAIMS[d][0] if d<4 else FOUR_DIGEST
        entries,_,_=gaps.read_charts(d,atoms,digest)
        for ids,(_,_,price,*_) in entries.items():
            seq=tuple(atoms[i] for i in ids)
            prices[seq]=min(price,prices.get(seq,10**6))
    assert len(prices)==23566
    return prices


@cache
def single(k,a,b):
    result=[None]*(k+3)
    result[0],result[a],result[b]=a,b,k+2
    rest=iter(i for i in range(k+3) if i not in (a,b,k+2))
    for i in range(k+3):
        if result[i] is None:
            result[i]=next(rest)
    return tuple(result)


@cache
def part(seq,supplement):
    q,k,c=chart(seq,False)
    values=[]
    for atom in seq:
        at=len(values)
        values.extend(at+x for x in atom)
    v=tuple(values)
    c=min(c,ordered_price(v,q),local_charts().get(seq,10**6))
    if supplement:
        c=min(c,extra_charts(supplement).get((q,v),10**6))
    for cut in range(1,len(seq)):
        a,b,l=part(seq[:cut],supplement)
        x,y,r=part(seq[cut:],supplement)
        c=min(c,l+r+rectangle_cost(a,y)+rectangle_cost(b,x))
    return q,k,c


@cache
def terminal(seq,supplement):
    q,k,c=part(seq,supplement)
    other=tuple(reflected(a) for a in reversed(seq))
    return q,k,min(c,part(other,supplement)[2])


def one_ended(d):
    failures=defaultdict(set)
    for m in range(6,12):
        for k in range(1,d+4):
            weight=d+3-k
            allowance=signed_allowance(m,d,False,False)
            for a,b in combinations(range(1,k+2),2):
                mark=single(k,a,b)
                assert reflected(mark)==single(k,k+2-b,k+2-a)
                def fits(widths):
                    q,l,c=terminal((mark,)+tuple(prior.component(x,0) for x in widths),False)
                    remaining=weight-sum(x-1 for x in widths)
                    return prior.overhead(m,q,l,c,remaining,0)<=allowance
                for widths in prior.tails(weight,0,m%3,d+3):
                    if fits(widths):
                        continue
                    remaining=weight-sum(x-1 for x in widths)
                    for extended in prior.tails(remaining,0,3,d+3):
                        all_widths=widths+extended
                        if not fits(all_widths):
                            failures[m,k,a,b,allowance].add(all_widths)
    return failures


def accepts(m,d,peak,h,cells,used,allowance,supplement):
    slots=len(cells)
    weight=d+3-(len(peak)-3)
    if slots<=2*h and 2*(slots+3)+d<=20:
        return True
    if used==weight:
        cells=[1 if x is None else x for x in cells]
    for length in range(slots%3,slots+1,3):
        for u in range(length+1):
            r=length-u
            if slots>2*h and max(0,u-h)+max(0,r-h)>slots-2*h:
                continue
            before,after=cells[slots-u:],cells[:r]
            if None in before+after:
                continue
            remaining=weight-sum(x-1 for x in before+after)
            if length==slots and remaining:
                continue
            seq=tuple(prior.component(x,0) for x in before)+(peak,)+tuple(prior.component(x,0) for x in after)
            q,k,c=terminal(seq,supplement)
            price=3*c-q*k if length==slots else prior.overhead(m,q,k,c,remaining,0)
            if price<=allowance:
                return True
    return False


def verify(d):
    expected = {
        8: (479, [171,691,894,431,375,534], 15208, 6720, 'three-eight'),
        9: (332, [160,450,437,26,102,994], 12707, 3472, 'three-nine'),
        10: (197, [85,198,769,21,34,126], 8094, 1957, 'three-ten'),
        11: (31, [0,18,39,17,5,7], 325, 123, 'three-eleven'),
    }
    keys, counts, pairs, extras, supplement = expected[d]
    prior.verify_line_bounds(prior.attach,prior.triple_charge)
    failures=one_ended(d)
    singles=[sum(len(v) for key,v in failures.items() if key[0]==m) for m in range(6,12)]
    assert len(failures)==keys and singles==counts
    compatible=extra=0
    for (m,k,a,b,limit),rights in failures.items():
        lefts=failures.get((m,k,k+2-b,k+2-a,limit),())
        peak=single(k,a,b)
        h=len(next(iter(rights)))
        for slots in range(m-3,2*h+7,6):
            for cells,used in compatible_ends(rights,lefts,slots,d+3-k):
                compatible+=1
                if not accepts(m,d,peak,h,cells,used,limit,False):
                    extra+=1
                    assert accepts(m,d,peak,h,cells,used,limit,supplement)
    assert (compatible,extra)==(pairs,extras)
    print('Three-positive height-one interval at difference',d,'one-ended counts',singles,
          'compatible pairs',compatible,'using supplementary charts',extra,'open',0,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--difference',type=int,choices=(8,9,10,11),default=11)
    verify(parser.parse_args().difference)
