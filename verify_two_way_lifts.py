"""Sharp wrapped bounds for two signed displacements and for affine two-color lifts.

A positive or negative subsequence in the latter lifts preserves its cyclic order
on the integer line. All local words for the increasing gather are reconstructed
from the padded binary words and the stable placement tables in this directory.
"""

from functools import cache
import gzip
from itertools import combinations, product
from math import gcd
from pathlib import Path

from verify_stable_rate import insert_maximal, ordered_band_bound as H, prices
from wrapped4_shuffles import base_plan
from wrapped4_single_site import turn


def cap(n):
    return (n*n//4+4)//3


def is_covered(n, area, excess):
    first_over = cap(n)+1+(area-cap(n)-1)%2
    return area+excess < 3*first_over


def binary_excess(residues):
    size = len(residues)
    lead = residues[0] if size%3 else 0
    gaps = [lead]+[(b-a)%3 for a,b in zip(residues,residues[1:])]
    bits = ''.join('1'*g+'0' for g in gaps)
    area = sum((size-j)*g for j,g in enumerate(gaps))
    return 3*base_plan(bits)[0]-area


def increasing_prices():
    tables = prices()
    for size in range(1,8):
        for code,rs in enumerate(product(range(3),repeat=size)):
            tables[size][code] = min(tables[size][code],binary_excess(rs))
    for size in range(8,11):
        row = []
        for code,rs in enumerate(product(range(3),repeat=size)):
            cost = min(tables[size-k][code//3**k]+tables[k][code%3**k]
                       for k in range(1,size))
            if cost>12:
                cost = min(cost,binary_excess(rs))
            row.append(cost)
        tables.append(row)
    assert [max(t) for t in tables[1:]]==[14,14,14,14,14,14,16,16,16,18]
    return tables


def maximum_histories(tables):
    # Each ordered run may use batches of up to seven. The larger uniform
    # prices are added afterwards, so the recurrence needs only 729 suffixes.
    suffix_costs = [tuple(tables[k][v%3**k] for k in range(7,0,-1))
                    for v in range(3**7)]
    states = {0:[(10000,)*6+(0,)]}
    worst = [0]
    for size in range(1,43):
        following = {}
        for suffix,histories in states.items():
            for r in range(3):
                v = 3*suffix+r
                group = following.setdefault(v%729,[])
                for hist in histories:
                    price = min(x+y for x,y in zip(hist,suffix_costs[v]))
                    insert_maximal(group,hist[1:]+(price,))
        states = following
        worst.append(max(hist[-1] for rows in states.values() for hist in rows))
        if size==36:
            earlier = {s:{tuple(x+8 for x in h) for h in hs} for s,hs in states.items()}
    assert earlier=={s:set(hs) for s,hs in states.items()}
    assert sum(map(len,states.values()))==4522
    assert all(3*x<=4*j+38 for j,x in enumerate(worst))
    return worst


def increasing_rate(tables):
    worst = maximum_histories(tables)
    @cache
    def bound(s):
        periods,rest = divmod(max(0,s-36),6)
        base = worst[s] if s<36 else worst[36+rest]+8*periods
        return min([H(s),base]+[bound(s-k)+max(tables[k]) for k in (8,9,10) if k<=s])
    return bound


def check_literal_words():
    records = {}
    with gzip.open(Path(__file__).with_name('two_displacement_words.txt.gz'),'rt') as f:
        for row in f:
            n,mask,*word = map(int,row.split())
            u = n//2-4
            order = [(i+(u if mask&(1<<(i%8)) else -u))%n for i in range(n)]
            for m in word:
                assert 1<=abs(m)<=n
                turn(order,abs(m)-1,4,1 if m>0 else -1)
            assert order==list(range(n)) and len(word)<=cap(n) and (n,mask) not in records
            records[n,mask] = len(word)
    assert len(records)==28
    maximum = []
    for n in (24,40,48,72):
        sizes = []
        for positions in combinations(range(8),4):
            orbit = set()
            for a in range(8):
                for sign in (1,-1):
                    mask = sum(1<<((a+sign*i)%8) for i in positions)
                    orbit.update((mask,255^mask))
            sizes.append(records[n,min(orbit)])
        maximum.append(max(sizes))
    return maximum


def two_values():
    remaining = []
    for n in range(20,144):
        for u in range(1,n):
            for v in range(1,min(u,n-u-1)+1):
                span = u+v
                if n*v%span or not u%3 or not v%3 or gcd(n,span)<=4:
                    continue
                area = (n*v//span)*u
                extra = min((16*n+204)//9,H(u)+H(n-u),H(v)+H(n-v))
                if not is_covered(n,area,extra):
                    remaining.append((n,u,v))
    assert remaining==[(24,8,8),(40,16,16),(48,20,20),(72,32,32)]
    # For d<=7, a non-half share differs from one half by at least 1/(2d).
    # Both the quadratic gap and its derivative suffice from n=144 onward.
    for d in range(1,8):
        assert 9*(144*144+144*(d*d*d-d)) > 4*d*d*(16*144+204+9)
        assert 9*(2*144+d*d*d-d)>4*d*d*16


def ordinary_choices(n,u,v):
    return min(H(u)+H(n-u-1),H(v)+H(n-v-1),
               *(H(b)+H(n-b) for b in range(u,n-v+1)))


def clean_bound(n,u,v,p,area,inc):
    """End chart with no positive correction crossing the seam."""
    left = p*u-area
    right = (n-p)*v-area
    assert min(left,right)>=0
    best = ordinary_choices(n,u,v)
    for A,B,pop,r,s in [(left,right,p,u,v),(right,left,n-p,v,u)]:
        if A<n:
            best = min(best,inc(r)+H(n-r-int(pop>2*A)))
        if A+B<n:
            # All sites in the last n-r-s positions belong to the rear.
            best = min(best,inc(r)+inc(s-int(pop>2*A+B))+H(n-r-s))
    return best


def finite_span(inc):
    before = []
    after = []
    for n in range(20,102):
        for u in range(1,n):
            for v in range(1,min(u,n-u-8)+1):
                initial = ordinary_choices(n,u,v)
                ideal = n*v//(u+v)
                maximum = max(min(p*u,(n-p)*v) for p in (ideal,ideal+1))
                if all(is_covered(n,x,initial) for x in (maximum,maximum-1)):
                    continue
                before.append((n,u,v))
                for p in range(v,n-u+1):
                    maximum = min(p*u,(n-p)*v)
                    for area in range(max(0,3*cap(n)-initial),maximum+1):
                        if is_covered(n,area,initial):
                            continue
                        if not is_covered(n,area,clean_bound(n,u,v,p,area,inc)):
                            after.append((n,u,v,p,area))
    assert len(before)==28 and {n-u-v for n,u,v in before}=={8}
    assert set(after)<= {(24,8,8,12,96)}
    return len(after)




def small_spans(inc):
    residual = {5:[],6:[],7:[]}
    for d in residual:
        for n in range(20,240):
            for u in range((n-d+1)//2,n-d):
                v = n-d-u
                base = ordinary_choices(n,u,v)
                for p in range(v,n-u+1):
                    top = min(p*u,(n-p)*v)
                    for area in range(max(0,3*cap(n)-base),top+1):
                        if not is_covered(n,area,clean_bound(n,u,v,p,area,inc)):
                            residual[d].append((n,u,v,p,area))
    assert residual[7]==[(20,7,6,9,61),(20,7,6,9,63),(22,8,7,10,80)]
    assert [(len(residual[d]),max(r[0] for r in residual[d])) for d in (5,6)]==[(2842,110),(289,86)]
    return residual


def mask_rot(mask, shift, n):
    return ((mask<<shift)|(mask>>(n-shift)))&((1<<n)-1)


def necklace_masks(n,p):
    # The recursion emits each rotation class of a fixed density once.
    digits = [0]*(n+1)
    def rec(t,period,ones,mask):
        if ones>p or ones+n+1-t<p:
            return
        if t==n+1:
            if n%period==0 and ones==p:
                yield mask
            return
        old = digits[t-period]
        digits[t] = old
        yield from rec(t+1,period,ones+old,mask|(old<<(t-1)))
        if not old:
            digits[t] = 1
            yield from rec(t+1,t,ones+1,mask|(1<<(t-1)))
    yield from rec(1,1,0,0)


def moved_mask(mask, n, steps):
    rows = {mask}
    for _ in range(steps):
        next_rows = set()
        for row in rows:
            can_move = row & ~mask_rot(row,1,n)
            while can_move:
                bit = can_move&-can_move
                can_move ^= bit
                next_rows.add((row^bit)|mask_rot(bit,n-1,n))
        rows = next_rows
    return rows


def rank_map(start, end, travel, n):
    shift,rem = divmod(sum(start)+travel-sum(end),n)
    if rem:
        return None
    k = len(start)
    return [end[(i+shift)%k]+n*((i+shift)//k)-v for i,v in enumerate(start)]


def actual_chart(x,b,seam,area):
    from verify_three_phase_charts import optimum
    n = len(x)
    rel = [(x[(j+seam)%n]-b-seam)%n for j in range(n)]
    front = sorted((v,i) for i,v in enumerate(rel) if v>i)
    rear = [v for i,v in enumerate(rel) if v<=i]
    assert len(front)==b
    total = extra = 0
    for sites in ([i for _,i in front],rear):
        depths = [v-sum(w<v for w in sites[:i]) for i,v in enumerate(sites)]
        total += sum(depths)
        if sites and sites[0]==0:
            sites,depths = sites[1:],depths[1:]
        extra += optimum([z%3 for z in depths],sites)
    assert total==area
    return is_covered(n,area,extra)


def finite_layouts(n,u,v,p,area):
    from math import comb
    d = n-u-v
    A,B = p*u-area,(n-p)*v-area
    gamma = p-v
    row_count = count = 0
    windows = [mask_rot((1<<d)-1,s,n) for s in range(n)]
    for src in necklace_masks(n,p):
        row_count+=next(j for j in range(1,n+1) if mask_rot(src,j,n)==src)
        levels = [(src&w).bit_count()-gamma for w in windows]
        if sum(max(0,j) for j in levels)>B or sum(max(0,-j) for j in levels)>A:
            continue
        ps = [i for i in range(n) if src&(1<<i)]
        ns = [i for i in range(n) if not src&(1<<i)]
        for dest in moved_mask(src,n,A):
            pt = [i for i in range(n) if dest&(1<<i)]
            nt = [i for i in range(n) if not dest&(1<<i)]
            dp = rank_map(ps,pt,-A,n)
            dn = rank_map(ns,nt,(n-p)*d+B,n)
            if dp is None or dn is None or any(t>0 or u+t<=0 for t in dp):
                continue
            if any(t<d or t>=v+d for t in dn):
                continue
            x = [0]*n
            for i,t in zip(ps,dp):
                x[i] = (i+u+t)%n
            for i,t in zip(ns,dn):
                x[i] = (i+u+t)%n
            assert any(actual_chart(x,u,s,area) for s in range(n)), x
            count += 1
    assert row_count==comb(n,p)
    return count


if __name__=='__main__':
    costs = increasing_prices()
    inc = increasing_rate(costs)
    two_values()
    remaining = finite_span(inc)
    groups = small_spans(inc)
    checks = [finite_layouts(*r) for r in groups[7]]
    assert checks==[2000,26,73]
    print('Verified three span-seven cases',checks)
    print('Verified increasing-gather histories, two-displacement reductions and',
          'the span-eight reduction; remaining literal cases',remaining)
    print('Maximum representative word lengths in the four orbits of mask families',
          check_literal_words())
