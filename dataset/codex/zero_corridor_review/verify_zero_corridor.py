"""Independent literal affine-source verification of the zero-corridor prefix."""

from itertools import product
from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
sys.path.insert(0,'/home/artgor/cayley/theory/diameter/exact_upper_codex')
from affine_code_three_probe import lift_from_code
from zero_corridor import certificate,zero_corridor_pair_prefix


def literal_code(w):
    n,minimum = len(w),min(w)
    result = []
    for i,target in enumerate(w):
        stop = max(i+n,target-minimum+n)
        result.append(sum(target>w[j%n]+(j//n)*n for j in range(i+1,stop+1)))
    return result


def literal_jump(w,start):
    n = len(w)
    cells = [start+k for k in range(4)]
    values = [w[i%n]+(i//n)*n for i in cells]
    change = sum(-1 if values[0]>x else 1 for x in values[1:])
    shifted = values[1:]+values[:1]
    out = list(w)
    for i,value in zip(cells,shifted):
        out[i%n] = value-(i//n)*n
    return tuple(out),change


def check(row):
    w,n = tuple(row['lift']),row['n']
    initial = literal_code(w)
    assert initial==row['initial_code']
    assert sum(w)==n*(n-1)//2 and sorted(x%n for x in w)==list(range(n))
    changes = []
    for start,direction in row['prefix']:
        assert direction==1
        before = sum(literal_code(w))
        w,change = literal_jump(w,start)
        assert sum(literal_code(w))==before+change
        changes.append(change)
    assert changes==row['prefix_changes']
    normalized = literal_code(w)
    assert normalized==row['normalized_code']
    assert all(c%3==0 for c in normalized)
    assert any(all(normalized[(i+k)%n]==0 for k in range(3)) for i in range(n))
    assert 3*len(changes)+sum(changes)==2
    for start,direction in row['path'][len(row['prefix']):]:
        assert direction==1
        w,change = literal_jump(w,start)
        assert change==-3
    assert w==tuple(range(n))
    assert len(row['path'])==(sum(initial)+2)//3
    displacement = [row['lift'][i]-i for i in range(n)]
    minimum = max(displacement)-min(displacement)<=n
    if minimum:
        assert sum(initial)<=n*n//4
        assert row['moves']<=(n*n//4+4)//3
    return len(row['path']),minimum


def place(n,p,d,U,V,rng):
    code = [rng.choice((0,3,6,9)) for _ in range(n)]
    pattern = [0,U]+[0]*d+[V,0,0]
    for k,value in enumerate(pattern):
        code[(p-1+k)%n] = value
    return code


def rejects(code,p,d):
    try:
        zero_corridor_pair_prefix(code,p,d)
    except ValueError:
        return
    raise AssertionError('An invalid source condition was accepted')


def main():
    rng = random.Random(2026112003)
    words = moves = prefix_moves = minimum_sources = wrapped = 0
    cases = dict(adjacent=0,gap_one=0,gap_two_ordered=0,gap_two_reversed=0)
    examples = []
    digest = hashlib.sha256()
    for d in list(range(18))+[24,37,60]:
        floor_u = max(2,d+(2-d)%3)
        increments = (0,3,9) if d<18 else (0,9)
        for U in (floor_u+x for x in increments):
            values = sorted({2,5,11,U,U+3} | ({U-3} if U>=5 else set()))
            if d>=18:
                values = sorted({2,U,U+12})
            for V,n,p_end in product(values,(d+5,d+8),(False,True)):
                p = n-2 if p_end else 0
                code = place(n,p,d,U,V,rng)
                w = lift_from_code(code)
                row = certificate(w,p,d)
                count,is_minimum = check(row)
                moves += count
                prefix_moves += len(row['prefix'])
                minimum_sources += is_minimum
                wrapped += any(start+3>=n for start,_ in row['prefix'])
                words += 1
                remaining = U-3*(d//3)
                branch = ('adjacent' if d%3==0 else 'gap_one' if d%3==1
                          else 'gap_two_ordered' if remaining<=V else 'gap_two_reversed')
                cases[branch] += 1
                digest.update(repr((n,p,d,code,row['path'])).encode())
                if not any(x.get('branch')==branch for x in examples) or (
                        d in (17,37,60) and p_end and len(examples)<14):
                    examples.append(dict(row,branch=branch,minimum_range_source=is_minimum))
    rejects([0,2,0,0,0,2,0,0],1,3)
    rejects([0,3,2,0,0],1,0)
    rejects([0,5,3,2,0,0],1,1)
    rejects([0,5,0,2,0,0,1],1,1)
    rejects([0,5,0,0,2,0],1,2)
    assert all(cases.values()) and wrapped
    here = Path(__file__).resolve().parent
    report = dict(complete=True,verified_affine_sources=words,
                  verified_prefix_moves=prefix_moves,verified_full_word_moves=moves,
                  branch_counts=cases,maximum_gap=60,maximum_period=68,
                  minimum_range_sources=minimum_sources,wrapped_prefix_sources=wrapped,
                  invalid_source_fixtures=5,waste_per_word=2,
                  source_constructor='affine_code_three_probe.lift_from_code',
                  verification='independent periodic inversion counts and literal label replay',
                  scope='uniform corridor gadget; physical equality requires a minimum source',
                  digest=digest.hexdigest(),
                  prefix_sha256=hashlib.sha256((here/'zero_corridor.py').read_bytes()).hexdigest())
    (here/'zero_corridor_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (here/'zero_corridor_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
