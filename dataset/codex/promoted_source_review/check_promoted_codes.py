"""Literal audit of the promoted marked/background code interface.

This checks code formulas and selector classification, not a sorting theorem.
"""

from itertools import permutations, product
from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
OLD = '/home/artgor/cayley/theory/diameter/exact_upper_codex'
sys.path.insert(0,OLD)
from aligned_binary_lift import certificate as aligned_source
from promoted_growth import impurities


def points(gaps):
    result,total = [],0
    for g in gaps:
        result.append(total)
        total += g+1
    return result


def literal_code(w):
    n = len(w)
    stop = n*(2+(max(w)-min(w))//n)
    return [sum(w[i] > w[j%n]+(j//n)*n for j in range(i+1,stop+1))
            for i in range(n)]


def marked_pair_code(tau,bits):
    m = len(tau)
    e = [0]*m
    for i in range(m):
        for j in range(i+1,m):
            signed = bits[i]-bits[j]-int(tau[j]<tau[i])
            if signed < 0:
                e[i] -= signed
            elif signed > 0:
                e[j] += signed
    return e


def check_model(tau,b,gaps,bits,left):
    m,n = len(tau),len(tau)+sum(gaps)
    a,v = n-b,b-sum(bits)
    p = points(gaps)
    markers = dict(zip(p,range(m)))
    w = tuple(p[tau[markers[j]]]+b-n*bits[markers[j]] if j in markers
              else j-a if j in left else j+b for j in range(n))
    assert len(left)==v and not left.intersection(markers)
    assert sum(w)==n*(n-1)//2 and sorted(x%n for x in w)==list(range(n))
    actual = literal_code(w)
    e = marked_pair_code(tau,bits)
    Z = [sum(j in left for j in range(point)) for point in p]
    predicted = [None]*n
    fg = []
    for t in range(m):
        F = sum(tau[i]>i and not bits[i] and i<=t<tau[i] for i in range(m))
        G = sum(tau[i]<i and bits[i] and tau[i]<=t<i for i in range(m))
        fg.append((F,G))
        for j in range(p[t]+1,p[t]+gaps[t]+1):
            predicted[j] = G if j in left else b+F
    assert tuple(fg)==impurities(tau,bits)
    types = [0]*4
    for i in range(m):
        ascending = tau[i]>i
        if bits[i]==int(ascending):
            predicted[p[i]] = e[i]+Z[tau[i]]-Z[i]+v*int(not ascending)
            types[0 if ascending else 1] += 1
        elif ascending:
            H = sum(gaps[i:tau[i]])
            predicted[p[i]] = e[i]+v+H
            types[2] += 1
        else:
            predicted[p[i]] = e[i]
            types[3] += 1
    assert actual==predicted, (tau,b,gaps,bits,left,w,actual,predicted)
    return dict(n=n,b=b,tau=tau,gaps=gaps,bits=bits,left=sorted(left),lift=w,
                code=actual,marked_code=e,impurities=fg,marked_types=types,
                R_background_impurity=sum(F>0 for F,G in fg),
                L_background_impurity=sum(G>0 for F,G in fg))


def minimum_lift(p):
    n = len(p)
    f = [(p[i]-i)%n for i in range(n)]
    k = sum(f)//n
    selected = set(sorted(range(n),key=lambda i:(f[i],i),reverse=True)[:k])
    w = tuple(i+f[i]-n*int(i in selected) for i in range(n))
    d = [w[i]-i for i in range(n)]
    assert sum(w)==n*(n-1)//2 and max(d)-min(d)<=n
    return w,sum(literal_code(w))


def classify(p):
    row = aligned_source(p)
    n,b = row['n'],row['b']
    a = n-b
    sigma,bits = row['sigma'],row['weights']
    A = sum(sigma[i]>i for i in range(n))
    D = sum(sigma[i]<i for i in range(n))
    fixed = [i for i in range(n) if sigma[i]==i]
    high = [i for i in range(n) if sigma[i]>i and not bits[i]]
    low = [i for i in range(n) if sigma[i]<i and bits[i]]
    if A>b:
        branch = 'ascending_promotions_all_R_backgrounds'
        assert len(high)==A-b and not low and all(not bits[i] for i in fixed)
    elif D>a:
        branch = 'descending_promotions_all_L_backgrounds'
        assert len(low)==D-a and not high and all(bits[i] for i in fixed)
    else:
        branch = 'ordinary'
        assert not high and not low and sum(bits[i] for i in fixed)==b-A
    min_w,min_length = minimum_lift(p)
    return dict(n=n,b=b,A=A,D=D,backgrounds=len(fixed),branch=branch,
                high_promotions=high,low_promotions=low,
                selected=[i for i in range(n) if bits[i]],sigma=sigma,lift=row['lift'],
                code=literal_code(row['lift']),affine_length=row['affine_length'],
                physical_minimum_length=min_length,minimum_lift=min_w,
                g=row['g'],D_bound=row['D'],waste_budget=3*row['D']-row['affine_length'])


def main():
    rng = random.Random(202611204)
    models = 0
    types = [0]*4
    R_impure=L_impure=0
    examples = []
    for m in range(2,6):
        for tau in permutations(range(m)):
            if any(tau[i]==i for i in range(m)):
                continue
            profiles = [[2]*m,[0]*(m-1)+[2*m],[i%3 for i in range(m)]]
            profiles[-1][-1] += 3
            for bits in product(range(2),repeat=m):
                for gaps in profiles:
                    n = m+sum(gaps)
                    p = points(gaps)
                    backgrounds = [j for j in range(n) if j not in p]
                    for b in range(3,n,3):
                        v = b-sum(bits)
                        if not 0<=v<=len(backgrounds):
                            continue
                        left = set(rng.sample(backgrounds,v))
                        row = check_model(tau,b,gaps,bits,left)
                        models += 1
                        for i,x in enumerate(row['marked_types']):
                            types[i] += x
                        R_impure += row['R_background_impurity']>0
                        L_impure += row['L_background_impurity']>0
                        if len(examples)<12 and (row['marked_types'][2] or row['marked_types'][3]):
                            examples.append(row)
    # This chosen-bit source cannot make any background code in gap zero
    # divisible by three: R codes are seven and L codes are one.
    blocked = check_model((1,0),6,(5,5),(0,1),set(range(1,6)))
    assert blocked['impurities'][0]==(1,1)

    diagnostics = []
    for n,s in ((9,4),(11,5),(22,11)):
        diagnostics.append(classify(tuple((i+s)%n for i in range(n))))
    p = list((i+8)%12 for i in range(12))
    p[10],p[11] = p[11],p[10]
    nonminimum = classify(tuple(p))
    assert nonminimum['affine_length']==33 and nonminimum['physical_minimum_length']==31
    diagnostics.append(nonminimum)
    sigma = list(range(22))
    sigma[:6] = [1,2,3,0,5,4]
    nonrotation = classify(tuple((sigma[i]+11)%22 for i in range(22)))
    assert nonrotation['physical_minimum_length']==117
    assert nonrotation['branch']!='ordinary'
    diagnostics.append(nonrotation)

    # Targeted classification checks are separate from the existing source
    # budget verification; no factorial-sized selector suite is rerun here.
    branches = {}
    for n in (11,12,15,22):
        for _ in range(20):
            row = classify(tuple(rng.sample(range(n),n)))
            branches[row['branch']] = branches.get(row['branch'],0)+1

    here = Path(__file__).resolve().parent
    report = dict(complete=True,literal_promoted_models=models,
                  marked_type_checks=dict(ordinary_ascending=types[0],ordinary_descending=types[1],
                                         promoted_ascending=types[2],promoted_descending=types[3]),
                  models_with_R_impurity=R_impure,models_with_L_impurity=L_impure,
                  targeted_selector_branches=branches,
                  scope='Code formulas and source-interface audit only; not a full diameter proof.',
                  verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (here/'promoted_code_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (here/'promoted_source_diagnostics.json').write_text(json.dumps(diagnostics,indent=2)+'\n')
    (here/'promoted_code_examples.json').write_text(json.dumps(examples+[blocked],indent=2)+'\n')
    print(json.dumps(report),flush=True)
    print(json.dumps([{key:row[key] for key in ('n','b','branch','affine_length','physical_minimum_length','waste_budget')}
                      for row in diagnostics]),flush=True)


if __name__=='__main__':
    main()
