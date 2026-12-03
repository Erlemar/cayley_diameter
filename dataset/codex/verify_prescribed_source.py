"""Literal source-feasibility and physical charged-word verification."""

from itertools import combinations,permutations,product
from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
from prescribed_source import source_for_residues,single_charge_one,paired_charges,single_charge_two
from verify_residue_capacity import physical_lift,literal_codes


def point_cells(gaps):
    out,total = [],0
    for gap in gaps:
        out.append(total)
        total += gap+1
    return out


def literal_residue_domain(tau,b,gaps,lower,upper):
    points = point_cells(gaps)
    n = len(tau)+sum(gaps)
    sets = [set(range(p+1,p+1+g)) for p,g in zip(points,gaps)]
    background = sorted(set(range(n))-set(points))
    initial = physical_lift(tau,b,gaps,[0]*len(tau))
    excess = sum(initial)-n*(n-1)//2
    assert excess%n==0
    v = excess//n
    domain = set()
    if not 0<=v<=len(background):
        return domain
    for chosen in combinations(background,v):
        selected = set(chosen)
        counts = [len(selected.intersection(gap)) for gap in sets]
        if not all(lower[i]<=counts[i]<=upper[i] for i in range(len(tau))):
            continue
        w = list(initial)
        for cell in selected:
            w[cell] -= n
        code = literal_codes(w)
        domain.add(tuple(code[p]%3 for p in points))
    return domain


def verify_source(row):
    w,n = tuple(row['lift']),row['n']
    code = literal_codes(w)
    assert sorted(x%n for x in w)==list(range(n))
    assert sum(w)==n*(n-1)//2
    displacement = [w[i]-i for i in range(n)]
    assert max(displacement)-min(displacement)<=n
    assert code==row['right_code'] and sum(code)==row['length']
    assert tuple(code[p]%3 for p in point_cells(row['gaps']))==tuple(row['target_residues'])
    return code


def literal_step(w,start,direction):
    n = len(w)
    cells = [start+k for k in range(4)]
    values = [w[j%n]+(j//n)*n for j in cells]
    if direction==1:
        change = sum(-1 if values[0]>x else 1 for x in values[1:])
        rotated = values[1:]+values[:1]
    else:
        change = sum(-1 if values[-1]<x else 1 for x in values[:-1])
        rotated = values[-1:]+values[:-1]
    out = list(w)
    for cell,value in zip(cells,rotated):
        out[cell%n] = value-(cell//n)*n
    return tuple(out),change


def verify_word(row):
    verify_source(row)
    w = tuple(row['lift'])
    literal_changes = []
    for start,direction in row['prefix']:
        before = sum(literal_codes(w))
        w,change = literal_step(w,start,direction)
        assert sum(literal_codes(w))==before+change
        literal_changes.append(change)
    assert literal_changes==row['prefix_changes']
    code,n = literal_codes(w),row['n']
    assert all(c%3==0 for c in code)
    assert any(all(code[(i+k)%n]==0 for k in range(3)) for i in range(n))
    assert sum(code)==row['tail_length']
    for start,direction in row['path'][len(row['prefix']):]:
        assert direction==1
        w,change = literal_step(w,start,direction)
        assert change==-3
    assert w==tuple(range(n))
    assert 3*len(row['path'])-row['length']==row['prefix_waste']
    N = (row['length']+2)//3
    N += (N-row['length'])%2
    assert row['moves']==N and N<=(n*n//4+4)//3
    return len(row['path'])


def main():
    rng = random.Random(202611201)
    models,comparisons,positive_sources,nonzero_targets = 0,0,0,0
    for m in range(2,7):
        pool = [p for p in permutations(range(m)) if not any(p[i]==i for i in range(m))]
        rng.shuffle(pool)
        for tau in pool[:10]:
            for bounded in (False,True):
                gaps = [rng.randrange(5) for _ in range(m)]
                while not 9<=m+sum(gaps)<=18:
                    gaps = [rng.randrange(5) for _ in range(m)]
                n = m+sum(gaps)
                b = 3*max(1,(n//2)//3)
                lower = [rng.randrange(g+1) if bounded else 0 for g in gaps]
                upper = [rng.randrange(lower[i],gaps[i]+1) if bounded else gaps[i] for i in range(m)]
                literal = literal_residue_domain(tau,b,gaps,lower,upper)
                for target in product(range(3),repeat=m):
                    row = source_for_residues(tau,b,gaps,target,lower,upper)
                    assert (row is not None)==(target in literal), (tau,b,gaps,lower,upper,target)
                    comparisons += 1
                    if row is not None:
                        verify_source(row)
                        positive_sources += 1
                        nonzero_targets += any(target)
                models += 1
    print(json.dumps(dict(stage='source_domain',models=models,comparisons=comparisons,
                          positive_sources=positive_sources)),flush=True)

    calls = (single_charge_one,paired_charges,single_charge_two)
    totals = {f.__name__:0 for f in calls}
    words = moves = wrapped_prefixes = 0
    examples = []
    fixtures = [(single_charge_one,(1,0),6,(2,7)),
                (paired_charges,(1,0,3,2),9,(3,0,3,8)),
                (single_charge_two,(1,2,0),9,(7,2,3))]
    for f,tau,b,gaps in fixtures:
        row = f(tau,b,gaps)
        assert row is not None
        moves += verify_word(row)
        words += 1
        totals[f.__name__] += 1
        examples.append(row)
    # All terminal corridor residues, long corridors, and exact minimum
    # physical sources with a=2. Every background is L in this family.
    for d in list(range(10))+[24,37,60]:
        r = (2-d)%3
        b = d+7+r
        row = paired_charges((1,0,3,2),b,(3,d,2,r))
        assert row is not None and row['corridor_length']==d
        assert row['a']==2 and row['moves']==2*b//3
        moves += verify_word(row)
        words += 1
        totals[paired_charges.__name__] += 1
        examples.append(row)
    for m in range(2,9):
        pool = [p for p in permutations(range(m)) if not any(p[i]==i for i in range(m))]
        rng.shuffle(pool)
        for tau in pool[:80]:
            gaps = [rng.randrange(7) for _ in range(m)]
            n = m+sum(gaps)
            if n<9:
                continue
            for b in range(max(3,3*((n//2)//3)-3),min(n,3*((n//2)//3)+7),3):
                for f in calls:
                    row = f(tau,b,gaps)
                    if row is None:
                        continue
                    moves += verify_word(row)
                    words += 1
                    totals[f.__name__] += 1
                    wrapped_prefixes += any(start+3>=n for start,_ in row['prefix'])
                    if len(examples)<20:
                        examples.append(row)
    # A compatible forward cycle plus one bad transposition, at central
    # rotations, with arbitrary growing cycle size: exact D(n)-k.
    for k in range(1,8):
        size = 3*k+1
        tau = tuple(list(range(1,size))+[0,size+1,size])
        gaps = [2]*len(tau)
        gaps[-1] += 3*(k-1)
        b = 6*k+3
        row = single_charge_one(tau,b,gaps)
        assert row is not None and row['n']==12*k+6
        assert row['charges']==[3*k,1]
        assert row['moves']==12*k*k+11*k+4
        moves += verify_word(row)
        words += 1
        totals[single_charge_one.__name__] += 1
        examples.append(row)
    # Forward cycle charge2: one source residue1, explicit zero/R supplies,
    # and exact D(n)-(k+1) at n=12(k+1).
    for k in range(7):
        m = 3*k+3
        tau = tuple((i+1)%m for i in range(m))
        gaps = [3]*m
        gaps[0],gaps[1] = 4,2
        b = 6*k+6
        row = single_charge_two(tau,b,gaps)
        assert row is not None and row['n']==12*(k+1)
        assert row['q']==3*k+2
        assert row['moves']==12*(k+1)**2-k
        moves += verify_word(row)
        words += 1
        totals[single_charge_two.__name__] += 1
        examples.append(row)
    assert all(totals.values()) and wrapped_prefixes
    here = Path(__file__).resolve().parent
    report = dict(complete=True,literal_source_models=models,
                  prescribed_residue_comparisons=comparisons,
                  verified_sources=positive_sources,sources_with_nonzero_targets=nonzero_targets,
                  verified_charged_words=words,verified_moves=moves,
                  word_counts=totals,wrapped_prefix_words=wrapped_prefixes,
                  physical_lower_bound='source degree zero and displacement range<=n',
                  scope='conditional charged families; arbitrary-input diameter still unproved',
                  source_sha256=hashlib.sha256((here/'prescribed_source.py').read_bytes()).hexdigest())
    (here/'prescribed_source_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (here/'prescribed_source_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
