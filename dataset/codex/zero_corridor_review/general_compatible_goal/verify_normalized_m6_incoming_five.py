"""Literal and complete-selector checks of normalized M6/incoming5 words."""

from itertools import product
from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from verify_zero_corridor import literal_code
from verify_r2_core_extension import jump
from clipping_factor import lift_from_code
from normalized_m6_incoming_five import normalized_m6_word


def check(row):
    source = tuple(row['source'])
    state = source
    code = literal_code(source)
    assert code==row['source_code']
    for (i,d),expected in zip(row['path'],row['changes']):
        state,change = jump(state,i,d)
        assert change==expected
    assert state==tuple(range(len(source)))
    assert 3*len(row['path'])-sum(code)==row['waste']<=6
    return len(row['path']),sum(i+3>=len(source) for i,_ in row['path'])


def main():
    rng = random.Random(2026112014)
    sources = []
    # Every cyclic placement of disjoint three-zero quotient stars in paired U gaps.
    for r in range(4,9):
        m = 2*r
        for child in product((0,3),repeat=m):
            if not any(child) or any(child[j] and any(child[(j+k)%m] for k in (1,2,3)) for j in range(m)):
                continue
            code = []
            for j in range(r):
                code.extend((6,child[2*j],child[2*j+1]))
            sources.append(tuple(code))
    # A low star in a singleton U gap gives a mixed run HLH.
    for r,cut in product((4,5,6,9,12,20),(0,1,2)):
        code = [6,3]+[6,0,0]*(r-1)
        sources.append(tuple(code[cut:]+code[:cut]))
    # A remote HHH run, both alone and alongside a low quotient star.
    for repeat in (1,2,3,6):
        code = [0,6,6,6,0,0,6,0,0,6,0]*repeat
        sources.append(tuple(code))
    for m in (24,32,40,60):
        for head in (0,1,2):
            child = [0]*m
            child[head] = 3
            code = []
            for j in range(m):
                code.append(child[j])
                if j%2:
                    code.extend([6]*(3 if j==m//2+1 else 1))
            sources.append(tuple(code))
    # Independent random U-gap layouts; acceptance is by the literal hypotheses.
    attempts = accepted = 0
    for m in (12,16,24,36):
        for _ in range(1000):
            child = [0]*m
            for j in range(m):
                if rng.random()<0.15 and not any(child[(j-k)%m] for k in (1,2,3)):
                    child[j] = 3
            if not any(child) or any(child[j] and any(child[(j+k)%m] for k in (1,2,3)) for j in range(m)):
                continue
            gaps = [rng.choice((0,0,1,1,1,2,3)) for _ in range(m)]
            if any(gaps[j]==gaps[(j+1)%m]==0 for j in range(m)):
                continue
            code = []
            for c,k in zip(child,gaps):
                code.append(c);code.extend([6]*k)
            attempts += 1
            source = lift_from_code(code)
            n = len(code)
            d = [source[i]-i for i in range(n)]
            a = max(code[i]-d[i] for i in range(n))
            if max(d)-min(d)>n or a>5:
                continue
            assert not any(code[i]>max(code[(i+j)%n] for j in (1,2,3)) for i in range(n))
            sources.append(tuple(code));accepted += 1
    words = moves = wrapped = 0
    cases = {}
    examples = []
    digest = hashlib.sha256()
    for code in sources:
        source = lift_from_code(code)
        n = len(code)
        d = [source[i]-i for i in range(n)]
        a = max(code[i]-d[i] for i in range(n))
        if a>5 or max(d)-min(d)>n:
            continue
        row = normalized_m6_word(source)
        used,crossed = check(row)
        words += 1;moves += used;wrapped += crossed
        cases[row['case']] = cases.get(row['case'],0)+1
        digest.update(repr((source,row['path'])).encode())
        if not any(x['case']==row['case'] for x in examples) or n>=50 and len(examples)<12:
            examples.append(row)
    assert cases.get('first_r2_core',0)>0
    assert any(k.startswith('perfect_clip_then_') for k in cases)
    report = dict(complete=True,verified_minimum_words=words,literal_moves=moves,
                  wrapped_moves=wrapped,case_counts=cases,
                  randomized_layout_attempts=attempts,accepted_randomized_layouts=accepted,
                  verification='literal periodic code, exact source hypotheses and complete affine word replay',
                  scope='normalized M6 incoming5 theorem; neither universal incoming5 nor full compatible closure',
                  digest=digest.hexdigest(),
                  constructor_sha256=hashlib.sha256((HERE/'normalized_m6_incoming_five.py').read_bytes()).hexdigest())
    (HERE/'normalized_m6_incoming_five_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'normalized_m6_incoming_five_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
