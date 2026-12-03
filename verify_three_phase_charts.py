"""Check coupled phase bounds on complete charts and integer diameter estimates."""
from functools import cache
from itertools import combinations
from pathlib import Path
from random import Random

from verify_stable_rate import ordered_band_bound as H, prices
from verify_zoned_gather import prefix_charge
from wrapped4_general import minimum_lift, outgoing_counts


def mean_sum(s):
    """Three times the worst joint mean, certified by verify_three_phase_rate.cpp."""
    values = (0,24,36,36,30,30,36,42,48,60,60,66,66,72,78,84,90,96,
              96,102,108,114,120,126,126,132,138,144,144,150,156,162,168,
              168,174,180,186,186,192,198,204,210)
    if s < 33:
        return values[s]
    cycles, offset = divmod(s-33, 9)
    return values[33+offset]+42*cycles


@cache
def suffix_extra(v):
    """Nine times the suffix mean, less fourteen per strictly moving request."""
    return max(3*sum(H(y+j) for j in range(3))-14*y for y in range(v+1))


@cache
def two_prefix_extra(k):
    """Include the one-phase changes of the central requests opening in the prefix."""
    take_one = (0,14,10)
    worst = 0
    for u in range(k+1):
        cost = 2*take_one[u%3]+take_one[(u+1)%3]
        worst = max(worst, 3*cost-28+96*u)
        for d in range(1,u+1):
            for z in range(d+1):
                cost = sum(H(z+j)+H(d-z+2-j) for j in range(3))
                worst = max(worst, 3*cost-14*(d+2)+96*(u-d))
    return worst


def seam_options(m, fixed, prefix_gaps):
    # Each mover occurs in prefix_gaps candidate prefixes and in two suffixes.
    # Among all good starts some suffix is no longer than their mean.
    for k in range(1+min(m,2*prefix_gaps*m//fixed+2)):
        good = fixed-prefix_gaps*m//(k+1)
        if good > 0:
            yield k, min(m,2*m//good)


@cache
def central_bounds(n, q):
    """Return ninths of two diameter excesses over the best adjacent area less q.

    The support bound includes the subtraction of the uncentered width loss.
    The common-phase bound has an integral upper rounding only at return.
    """
    m = min(2*q,n-1)
    fixed = n-m
    huge = 100*n+1000
    mean = support = huge
    if fixed >= 4:
        mean = 14*n+608+104*m//fixed
        for k,v in seam_options(m,fixed,1):
            if k > 12:
                break
            boundary = 84 if q+2-k-v >= 4 else 132
            mean = min(mean,14*n+boundary+two_prefix_extra(k)+2*suffix_extra(v))
    if fixed > 8:
        for k,v in seam_options(m,fixed,5):
            if k > 12:
                break
            # X^2-floor(X^2) is zero or 1/4. The correction in ninths is
            # at most 1/(2(F-8)) for odd n after subtracting the width loss.
            support = min(support,34*m+510+prefix_charge(k,14)+2*suffix_extra(v))
    return mean, support


def center_only_bound(n):
    """A width-independent integer bound including the small-quota alternative."""
    top = n*n//4
    best = (top+4)//3
    for q in range(6,(16*n+204)//9+1):
        uniform = 16*n+204
        mean,support = central_bounds(n,q)
        centered = min(uniform,mean,support)
        # If min(a,b)<q+4 is possible, the canonical uniform bound still applies.
        delta = max(0,n-2*(q+3))
        outer = uniform-9*(delta*delta//4)
        candidate = (9*(top-q)+max(centered,outer))//27
        best = max(best,candidate)
    return best


@cache
def residue_margin(lo, hi):
    if hi < 0:
        return 80
    lo = max(0,lo)
    # The intercept is periodic from length 33. One period suffices after it.
    end = min(hi,max(33,lo)+8)
    return max(3*mean_sum(s)-14*s for s in range(lo,end+1))


def width_bound(n):
    top = n*n//4
    best = (top+4)//3
    for b in range(n):
        a = n-b
        area = a*b
        ordered = H(b)+H(a-1)
        for q in range(6,min(area,area+ordered-3*best)+1):
            m = min(2*q,n-1)
            fixed = n-m
            w9 = 9*min(ordered,14*m+14)
            if fixed >= 4 and min(a,b) >= q+2:
                w9 = min(w9,14*n+608+104*m//fixed)
                for k,v in seam_options(m,fixed,1):
                    if k > 8:
                        break
                    margin = sum(residue_margin(s-2-k-v,s-2) for s in (a,b))
                    w9 = min(w9,14*n+margin+two_prefix_extra(k)+2*suffix_extra(v)-28)
            if fixed > 8 and min(a,b) >= q+4:
                width = (a-b)**2//(2*(fixed-8))
                for k,v in seam_options(m,fixed,5):
                    if k > 8:
                        break
                    w9 = min(w9,34*m+510+prefix_charge(k,14)+2*suffix_extra(v)+width)
            length = (9*(area-q)+w9)//27
            length -= (length-area+q)%2
            best = max(best,length)
    return best


@cache
def rates():
    table = prices()
    rules = {}
    filename = Path(__file__).with_name('stable_order_rules.txt')
    for line in filename.read_text().splitlines():
        if line and not line.startswith('#'):
            word, mask, price = line.split()
            for bit in (range(4) if mask == '-1' else (int(mask),)):
                rules[int(word,3),len(word),bit] = int(price)
    return table,rules


def optimum(residue, sources):
    table,rules = rates()
    out = [0]
    for end in range(1,len(residue)+1):
        code = mask = 0
        if end >= 3:
            a,b,c = sources[end-3:end]
            mask = 2*(a<b)+(b<c)  # Reflect a left gathering to the right.
        best = 10000
        for k in range(1,min(8,end)+1):
            code += residue[end-k]*3**(k-1)
            price = table[k][code] if k < 8 else 1000
            price = min(price,rules.get((code,k,mask),1000))
            best = min(best,out[end-k]+price)
        out.append(best)
    return out[-1]


def chart_arrays(relative, b, fixed_prefix, selected, core):
    fixed = [i for i,v in enumerate(relative) if v == i]
    orders = (sorted((relative[i],i) for i in selected),
              [(i,v) for i,v in enumerate(relative) if i not in selected])
    regions = []
    adjacent = 0
    for rows in orders:
        seen = []
        pieces = [([],[]) for _ in range(3)]
        for coord,src in rows:
            depth = src-sum(i<src for i in seen)
            seen.append(src)
            adjacent += depth
            where = 0 if coord <= fixed[fixed_prefix-1] else 2 if coord >= fixed[-2] else 1
            pieces[where][0].append(depth%3)
            pieces[where][1].append(src)
        regions.append(pieces)
    assert adjacent == b*(len(relative)-b)-core
    return regions


def check_physical(rng, prefix_size):
    n = rng.randrange(22,100)
    m = rng.randrange(2,n-prefix_size-5)
    sites = sorted(rng.sample(range(n),m))
    perm = sites[:]
    while any(i == j for i,j in zip(sites,perm)):
        rng.shuffle(perm)
    relative = list(range(n))
    for i,j in zip(sites,perm):
        relative[i] = j
    fixed = [i for i,v in enumerate(relative) if i == v]
    seam = rng.choice(fixed)
    relative = [(relative[(i+seam)%n]-seam)%n for i in range(n)]
    fixed = [i for i,v in enumerate(relative) if i == v]
    positive = {i for i,v in enumerate(relative) if i < v}
    number = rng.randrange(len(fixed)-prefix_size-1)
    central = set(rng.sample(fixed[prefix_size:-2],number))
    base = (prefix_size-2)//2
    b = len(positive)+number+base+2
    p = [(v+b)%n for v in relative]
    q = b*(n-b)-sum(outgoing_counts(minimum_lift(p)))
    phases = []
    for j in range(3):
        if prefix_size == 2:
            left = fixed[:j]
        else:
            left = rng.choice(list(combinations(fixed[:prefix_size],base+j)))
        chosen = positive|central|set(left)|set(fixed[-2:][:2-j])
        phases.append(chart_arrays(relative,b,prefix_size,chosen,q))
    prefix_end = fixed[prefix_size-1]
    u = prefix_end+1-prefix_size
    v = n-fixed[-2]-2
    d = sum(i != j and max(i,j) <= prefix_end for i,j in enumerate(relative))
    e = 0
    total = 0
    for band in range(2):
        sign = 1 if band else -1
        rows = [phase[band][1] for phase in phases]
        sites = rows[0][1]
        assert all(source == sites for _,source in rows)
        ideal = []
        changes = 0
        for idx,src in enumerate(sites):
            choices = [(res[idx]-sign*j)%3 for j,(res,_) in enumerate(rows)]
            best = max(range(3),key=choices.count)
            ideal.append(best)
            count = 3-choices.count(best)
            if src > prefix_end:
                assert count == 0
            else:
                e += 1
                assert count <= (1 if prefix_size == 2 else 2)
            changes += count
        shifts = [optimum([(v+sign*j)%3 for v in ideal],sites) for j in range(3)]
        actual = sum(optimum(res,sites) for res,_ in rows)
        assert sum(shifts) <= mean_sum(len(sites))
        assert actual <= sum(shifts)+16*changes
        total += actual
        total += sum(optimum(*phase[band][zone]) for phase in phases for zone in (0,2))
    assert e <= 2*(u-d)
    if prefix_size == 2:
        # A prefix can additionally exploit the depth-zero first fixed label.
        price = sum(optimum(*phase[band][0]) for phase in phases for band in range(2))
        if d == 0:
            single = (0,14,10)
            total -= max(0,price-2*single[u%3]-single[(u+1)%3])
        assert 3*total <= 14*n+132+two_prefix_extra(u)+2*suffix_extra(v)
    return n,e


if __name__ == '__main__':
    rng = Random(224614)
    for prefix_size in (2,6):
        rows = [check_physical(rng,prefix_size) for _ in range(250)]
        print('Prefix',prefix_size,'verified charts',len(rows),
              'central requests opening in the prefix',sum(v for _,v in rows))
    worst = max((918*center_only_bound(n)-306*(n*n//4)-413*n,n) for n in range(12,900))
    assert worst == (15855,807) and worst[0] <= 918*18
    print('Largest finite allowance above the linear formula in units of 1/918:',worst)
    for n in (100,128,1000):
        print(n,center_only_bound(n),width_bound(n))
