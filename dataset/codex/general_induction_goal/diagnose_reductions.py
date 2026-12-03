"""Finite diagnostics for general six-vertex induction obligations.

These refute specific raw-reduction premises, not the diameter conjecture.
No parent/Claude source is modified.
"""

from itertools import combinations
from pathlib import Path
import hashlib
import json
import sys

sys.dont_write_bytecode = True
OLD = '/home/artgor/cayley/theory/diameter/exact_upper_codex'
BAND = '/home/artgor/cayley/theory/diameter/band'
sys.path.insert(0,OLD)
sys.path.insert(0,BAND)
from ordinal_heredity import delete_vertex
from nr_check import contract

HERE = Path(__file__).resolve().parent


def ordinal_q(tau):
    m = len(tau)
    A = sum(tau[i]>i for i in range(m))
    E = sum(abs(int(tau[i]>i)-int(tau[j]>j)-int(tau[j]<tau[i]))
            for i in range(m) for j in range(i+1,m))
    return A*(m-A)-E


def cycle_count(tau):
    used = set()
    count = 0
    for i in range(len(tau)):
        if i in used:
            continue
        count += 1
        while i not in used:
            used.add(i)
            i = tau[i]
    return count


def length(w):
    n = len(w)
    return sum(abs((w[j]-w[i])//n) for i in range(n) for j in range(i+1,n))


def generators(n,wrapped=True):
    out = []
    for start in range(n if wrapped else n-3):
        slots = [(start+k)%n for k in range(4)]
        for direction in (1,-1):
            g = list(range(n))
            for k,i in enumerate(slots):
                g[i] = slots[(k+direction)%4]
            out.append(tuple(g))
    assert len(set(out))==len(out)
    return out


def compose(p,q):
    return tuple(p[i] for i in q)


def ball(n,radius,wrapped=True):
    gs = generators(n,wrapped)
    seen = {tuple(range(n))}
    frontier = list(seen)
    layers = [1]
    for _ in range(radius):
        fresh = set()
        for p in frontier:
            for g in gs:
                q = compose(p,g)
                if q not in seen:
                    fresh.add(q)
        seen.update(fresh)
        frontier = list(fresh)
        layers.append(len(fresh))
    return seen,layers,gs


def check_nonmatching_literature_lead():
    B,layers,gs = ball(6,4,wrapped=False)
    witness = (5,4,3,2,1,0)
    assert witness not in B
    listing = json.dumps(sorted(B),separators=(',',':')).encode()
    certificate = dict(n=6,radius=4,wrapped=False,generators=gs,witness=witness,
                       cumulative_ball=sorted(B),layers=layers)
    (HERE/'nonwrapping_n6_ball4.json').write_text(json.dumps(certificate,indent=2)+'\n')
    report = dict(title='CayleyPy-4 Conjecture11: consecutive four-cycle diameter',
                  page='https://www.trureturing.org/research/chervov-2026-cayleypy4-conjecture-eleven-refutation/',
                  paper='https://arxiv.org/abs/2603.22195v1',section='8.5',printed_page=57,
                  proof_source='https://github.com/the-omega-institute/trureturing/blob/bba1aad31d92f0ac31774c3a7e7c04a3db945c56/D5/S0/CayleyGrowth/ConsecutiveFourCycleDiameterRefutation.result.lean',
                  graph='Sn, consecutive NONWRAPPING four-cycles and inverses',
                  stated_domain='n>=6',stated_formula_at_n6='n(n-1)/6-1=4',
                  witness=witness,generators=gs,layers=layers,ball_size=len(B),
                  ball_sha256=hashlib.sha256(listing).hexdigest(),
                  lower_bound_verified=5,matches_user_target=False,
                  mismatch='Our graph wraps every consecutive window, our domain is n=9 or n>=11, and our bound is different.')
    (HERE/'literature_lead_scope.json').write_text(json.dumps(report,indent=2)+'\n')
    return {key:report[key] for key in ('ball_size','layers','lower_bound_verified','matches_user_target')}


def check_zero_folding_family(r):
    word = [0]
    for k in range(1,r+1):
        word.extend((2*k,2*k-1))
    m,n,b = 2*r+1,4*r+2,2*r+1
    tau = [None]*m
    for i,j in zip(word,word[1:]+word[:1]):
        tau[i] = j
    tau = tuple(tau)
    assert ordinal_q(tau)==m-1 and cycle_count(tau)==1
    sigma = list(range(n))
    for i in range(m):
        sigma[2*i] = 2*tau[i]
    p = tuple((sigma[i]+b)%n for i in range(n))
    assert all((p[(i+1)%n]-p[i])%n!=1 for i in range(n))
    inverse = [None]*n
    for i,x in enumerate(p):
        inverse[x] = i
    reflected = tuple((-p[(-i)%n])%n for i in range(n))
    assert all((inverse[(i+1)%n]-inverse[i])%n!=1 for i in range(n))
    assert all((reflected[(i+1)%n]-reflected[i])%n!=1 for i in range(n))
    for offset in range(n):
        reference = tuple((p[i]-offset)%n for i in range(n))
        assert not any(all(reference[(i+k)%n]==(i+k+direction)%n for k in range(6))
                       for i in range(n) for direction in (1,-1))
    left = set(range(1,2*(r+1),2))
    w = tuple(2*tau[i//2]+b-n*int(tau[i//2]>i//2) if i%2==0
              else i+b-n*int(i in left) for i in range(n))
    assert sum(w)==n*(n-1)//2 and sorted(x%n for x in w)==list(range(n))
    assert length(w)==b*b-2*r
    initial = tau
    steps,total_K = 0,0
    while tau:
        child,K = delete_vertex(tau,0)
        assert ordinal_q(tau)-ordinal_q(child)==1+2*K and K==0
        tau = child
        steps += 1
        total_K += K
    assert steps==2*r and total_K==0
    return dict(r=r,n=n,tau=initial,cycle_distance=2*r,deficit=2*r,
                physical_minimum_length=b*b-2*r,no_initial_rigid_triples=True,
                no_six_chain_at_any_reference_offset=True,deletion_steps=steps,total_K=total_K)


def check_raw_base16_counter():
    tau = (6,5,3,4,2,1,0,8,7)
    points = (0,4,5,6,7,8,9,10,15)
    sigma = list(range(16))
    for i,x in enumerate(points):
        sigma[x] = points[tau[i]]
    p = tuple((x+8)%16 for x in sigma)
    expected_parent = (1,9,10,11,0,14,15,13,12,8,7,3,4,5,6,2)
    assert p==expected_parent
    backgrounds = (1,2,3,11,12,13,14)
    expected_child = (1,0,8,9,7,6,5,4,3,2)
    sources=with_packets=pairs=0
    examples = []
    for L in combinations(backgrounds,3):
        L = set(L)
        w = tuple(sigma[i]+8-16*int(sigma[i]>i) if i in points
                  else i+8-16*int(i in L) for i in range(16))
        assert tuple(x%16 for x in w)==p and sum(w)==16*15//2 and length(w)==59
        raw = [i for i in range(14) if w[i+1]==w[i]+1 and w[i+2]==w[i]+2]
        assert all(i in (1,11,12) for i in raw)
        R = [i for i in raw if w[i]-i==8]
        neg = [i for i in raw if w[i]-i==-8]
        sources += 1
        feasible = False
        for first in R:
            for second in neg:
                if set(range(first,first+3)).intersection(range(second,second+3)):
                    continue
                middle = contract(w,first)
                mapped_second = second-3 if second>first else second
                assert middle[mapped_second+1]==middle[mapped_second]+1
                assert middle[mapped_second+2]==middle[mapped_second]+2
                child = contract(middle,mapped_second)
                assert tuple(x%10 for x in child)==expected_child
                feasible = True
                pairs += 1
                if len(examples)<2:
                    examples.append(dict(parent_lift=w,R_start=first,L_start=second,child_lift=child))
        with_packets += feasible
    assert sources==35 and pairs>0

    # Complete radius4 meet-in-the-middle lower certificate on the actual
    # wrapped n10 graph. Inverse closure makes p B4 intersect B4 equivalent
    # to a word of length at most eight. Even permutation parity excludes nine.
    B,layers,gs = ball(10,4,wrapped=True)
    hits = [q for q in B if compose(expected_child,q) in B]
    assert not hits
    parity = sum(expected_child[i]>expected_child[j] for i in range(10) for j in range(i+1,10))%2
    assert parity==0
    report = dict(parent_n=16,parent_permutation=p,parent_minimum_length=59,parent_D=22,
                  ordinary_sources_checked=sources,sources_with_both_packet_types=with_packets,
                  raw_balanced_contractions_checked=pairs,physical_child=expected_child,
                  child_D=9,child_distance_lower_bound=10,child_even_parity=True,
                  wrapped_n10_generators=gs,wrapped_n10_radius4_layers=layers,
                  wrapped_n10_ball_size=len(B),MITM_intersection_empty=True,
                  ball_sha256=hashlib.sha256(json.dumps(sorted(B),separators=(',',':')).encode()).hexdigest(),
                  examples=examples,
                  scope='No raw balanced homogeneous packet contraction reaches a D(10)-sortable child in these sources; no claim about d4(parent).')
    (HERE/'raw_base16_counterexample.json').write_text(json.dumps(report,indent=2)+'\n')
    return {key:report[key] for key in ('ordinary_sources_checked','sources_with_both_packet_types',
                                      'raw_balanced_contractions_checked','wrapped_n10_ball_size',
                                      'wrapped_n10_radius4_layers','child_distance_lower_bound')}


def main():
    lead = check_nonmatching_literature_lead()
    print(json.dumps(dict(stage='nonmatching_literature',**lead)),flush=True)
    family = [check_zero_folding_family(r) for r in range(4,21)]
    (HERE/'zero_folding_obstruction.json').write_text(json.dumps(dict(complete=True,cases=family),indent=2)+'\n')
    print(json.dumps(dict(stage='zero_folding',cases=len(family),maximum_period=max(x['n'] for x in family))),flush=True)
    counter = check_raw_base16_counter()
    report = dict(complete=True,nonmatching_literature=lead,
                  zero_folding_cases=len(family),raw_base16=counter,
                  scope='Structural induction diagnostics only; full diameter bound remains unproved.',
                  verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (HERE/'general_reduction_diagnostics.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
