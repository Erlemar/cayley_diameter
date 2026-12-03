"""Exact bounded gap counts for prescribed marked residues, and charged words.

The local gadgets come from the independent charge-gadget audit and Claude's
odd-charge correction. Every caller constructs an actual ordinary minimum
lift, checks the prefix on that lift, and then invokes the perfect finisher.
"""

from itertools import product
import sys

sys.dont_write_bytecode = True
from residue_capacity import problem, make_lift, right_code, finish_right
from nr_check import apply_move, check_path, g_of
from charge_gadget_review.gadgets import single_one_prefix
from zero_corridor_review.zero_corridor import zero_corridor_pair_prefix


def positions(gaps):
    out,at = [],0
    for gap in gaps:
        out.append(at)
        at += gap+1
    return out


def prescribed_counts(tau,b,gaps,residues,lower=None,upper=None):
    """Yield a count witness for each feasible cycle phase.

    This is complete for prescribed residues and per-gap count intervals.
    It does not enumerate every allocation inside an admissible phase.
    """
    data = problem(tau,b,gaps)
    m,v,blocks = data['m'],data['v'],data['blocks']
    residues = tuple(residues)
    lower = tuple(lower) if lower is not None else (0,)*m
    upper = tuple(upper) if upper is not None else tuple(gaps)
    if len(residues)!=m or any(not isinstance(x,int) or not 0<=x<3 for x in residues):
        raise ValueError('one residue in {0,1,2} per marked point is required')
    if len(lower)!=m or len(upper)!=m or any(
            not isinstance(lower[i],int) or not isinstance(upper[i],int)
            or not 0<=lower[i]<=upper[i]<=gaps[i] for i in range(m)):
        raise ValueError('use consistent lower/upper L-count bounds inside each gap')
    if not 0<=v<=sum(gaps) or any(
            sum(data['constants'][i]-residues[i] for i in block)%3 for block in blocks):
        return
    base,owner = [None]*m,[None]*m
    for k,block in enumerate(blocks):
        start = min(block)
        base[start] = 0
        at = start
        while True:
            owner[at] = k
            nxt = tau[at]
            value = (base[at]+residues[at]-data['constants'][at])%3
            if nxt==start:
                assert value==0
                break
            base[nxt] = value
            at = nxt
    for tail in product(range(3),repeat=len(blocks)-1):
        phases = (0,)+tail
        z = [(base[i]+phases[owner[i]])%3 for i in range(m)]
        least = [(z[i+1]-z[i])%3 for i in range(m-1)]+[(v-z[-1])%3]
        first = [lower[i]+(least[i]-lower[i])%3 for i in range(m)]
        if any(first[i]>upper[i] for i in range(m)):
            continue
        assert (v-sum(first))%3==0
        K = (v-sum(first))//3
        caps = [(upper[i]-first[i])//3 for i in range(m)]
        if not 0<=K<=sum(caps):
            continue
        counts,remaining = list(first),K
        for i in range(m):
            used = min(caps[i],remaining)
            counts[i] += 3*used
            remaining -= used
        assert remaining==0 and sum(counts)==v
        assert all(lower[i]<=counts[i]<=upper[i] for i in range(m))
        yield dict(data,target_residues=residues,phases=phases,cumulative_residues=z,
                   minimum_counts=first,triple_capacities=caps,extra_triples=K,
                   lower_counts=lower,upper_counts=upper,left_counts=counts,
                   points=positions(gaps))


def materialize(row,left_cells=None):
    w = make_lift(row['tau'],row['b'],row['gaps'],row['left_counts'],left_cells)
    n = row['n']
    assert sum(w)==n*(n-1)//2
    displacement = [w[i]-i for i in range(n)]
    assert max(displacement)-min(displacement)<=n
    code = right_code(w)
    assert sum(code)==row['a']*row['b']-row['q']
    assert all(code[p]%3==r for p,r in zip(row['points'],row['target_residues']))
    marked = set(row['points'])
    assert all(code[i]==(0 if w[i]-i==-row['a'] else row['b'])
               for i in range(n) if i not in marked)
    return dict(row,lift=w,right_code=code,length=sum(code))


def source_for_residues(tau,b,gaps,residues,lower=None,upper=None):
    row = next(prescribed_counts(tau,b,gaps,residues,lower,upper),None)
    return None if row is None else materialize(row)


def pinned_sources(data,residues,force_l,force_r):
    n,m = data['n'],data['m']
    force_l,force_r = {x%n for x in force_l},{x%n for x in force_r}
    points = positions(data['gaps'])
    if force_l.intersection(force_r) or (force_l|force_r).intersection(points):
        return
    cells = [tuple(range(p+1,p+1+g)) for p,g in zip(points,data['gaps'])]
    lower = [len(force_l.intersection(gap)) for gap in cells]
    upper = [len(gap)-len(force_r.intersection(gap)) for gap in cells]
    for row in prescribed_counts(data['tau'],data['b'],data['gaps'],residues,lower,upper):
        left = set(force_l)
        for i,gap in enumerate(cells):
            remaining = row['left_counts'][i]-len(force_l.intersection(gap))
            for cell in gap:
                if remaining and cell not in left and cell not in force_r:
                    left.add(cell)
                    remaining -= 1
            assert remaining==0
        assert force_l<=left and not left.intersection(force_r)
        yield materialize(row,sorted(left))


def finish_prefix(row,prefix,waste):
    w = tuple(row['lift'])
    changes = []
    for start,direction in prefix:
        w,change = apply_move(w,start,direction)
        changes.append(change)
    assert 3*len(prefix)+sum(changes)==waste
    code = right_code(w)
    assert all(c%3==0 for c in code)
    n = row['n']
    assert any(all(code[(start+k)%n]==0 for k in range(3)) for start in range(n))
    tail = finish_right(w)
    assert tail is not None
    word = prefix+tail
    assert check_path(row['lift'],word)
    assert 3*len(word)-row['length']==waste
    assert len(word)==g_of(row['length'])
    assert len(word)<=(n*n//4+4)//3
    return dict(row,prefix=prefix,prefix_changes=changes,prefix_waste=waste,
                path=word,moves=len(word),tail_length=sum(code))


def single_charge_one(tau,b,gaps):
    """One charge-1 cycle, using an isolated carrier and waste four."""
    data = problem(tau,b,gaps)
    bad = [i for i,c in enumerate(data['charges']) if c%3]
    if len(bad)!=1 or data['charges'][bad[0]]%3!=1:
        return None
    for carrier in data['blocks'][bad[0]]:
        if gaps[(carrier-1)%data['m']]<2 or gaps[carrier]<2:
            continue
        p = positions(gaps)[carrier]
        residues = [0]*data['m']
        residues[carrier] = 2
        for row in pinned_sources(data,residues,(p-1,p+1,p+2),(p-2,)):
            code,n = row['right_code'],data['n']
            assert [code[(p+k)%n] for k in (-2,-1,1,2)]==[b,0,0,0]
            assert code[p]>=2 and code[p]%3==2
            prefix = [((p-2)%n,-1),((p-1)%n,-1),((p-2)%n,-1)]
            result = finish_prefix(row,prefix,4)
            assert result['prefix_changes']==[-1,-1,-3]
            return dict(result,gadget='single_charge_one',carriers=[carrier])
    return None


def paired_charges(tau,b,gaps):
    """Two charge-1 cycles, or one charge-2 cycle, across an L-only gap."""
    data = problem(tau,b,gaps)
    bad = [i for i,c in enumerate(data['charges']) if c%3]
    pair = len(bad)==2 and all(data['charges'][i]%3==1 for i in bad)
    single = len(bad)==1 and data['charges'][bad[0]]%3==2
    if not (pair or single):
        return None
    owner = {i:k for k,block in enumerate(data['blocks']) for i in block}
    m = data['m']
    for first in range(m):
        second = (first+1)%m
        if gaps[(first-1)%m]<1 or gaps[second]<2:
            continue
        if pair and {owner[first],owner[second]}!=set(bad):
            continue
        if single and not owner[first]==owner[second]==bad[0]:
            continue
        p,n,d = positions(gaps)[first],data['n'],gaps[first]
        second_cell = (p+d+1)%n
        residues = [0]*m
        residues[first]=residues[second]=2
        forced_l = tuple(range(p+1,p+d+1))+(p-1,second_cell+1,second_cell+2)
        for row in pinned_sources(data,residues,forced_l,()):
            code = row['right_code']
            assert code[p]%3==code[second_cell]%3==2 and code[p]>=d
            assert all(code[cell%n]==0 for cell in forced_l)
            prefix = zero_corridor_pair_prefix(code,p,d)
            result = finish_prefix(row,prefix,2)
            assert result['prefix_changes'].count(-1)==1
            assert all(change in (-3,-1) for change in result['prefix_changes'])
            return dict(result,gadget='paired_charges',carriers=[first,second],corridor_length=d)
    return None


def single_charge_two(tau,b,gaps):
    """One charge-2 cycle, using two R heads and four following L cells."""
    data = problem(tau,b,gaps)
    bad = [i for i,c in enumerate(data['charges']) if c%3]
    if len(bad)!=1 or data['charges'][bad[0]]%3!=2:
        return None
    for carrier in data['blocks'][bad[0]]:
        if gaps[(carrier-1)%data['m']]<2 or gaps[carrier]<4:
            continue
        p,n = positions(gaps)[carrier],data['n']
        residues = [0]*data['m']
        residues[carrier] = 1
        for row in pinned_sources(data,residues,(p+1,p+2,p+3,p+4),(p-2,p-1)):
            code = row['right_code']
            assert code[(p-2)%n]==code[(p-1)%n]==b
            assert code[p]>=1 and code[p]%3==1
            assert all(code[(p+k)%n]==0 for k in (1,2,3,4))
            prefix = single_one_prefix(code,(p-2)%n)
            return dict(finish_prefix(row,prefix,2),gadget='single_charge_two',carriers=[carrier])
    return None
