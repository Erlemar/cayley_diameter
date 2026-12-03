"""Literal affine checks of the all-height normalized star-capacity theorem."""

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
from star_capacity_sorter import star_capacity_word


def check(row):
    source = tuple(row['source'])
    state = source
    code = literal_code(source)
    n = len(source)
    assert code==row['source_code']
    for (i,d),expected in zip(row['path'],row['changes']):
        state,change = jump(state,i,d)
        assert change==expected
    assert state==tuple(range(n))
    assert 3*len(row['path'])-sum(code)==row['waste']<=6
    return len(row['path']),sum(i+3>=n for i,_ in row['path'])


def source_from_u(child,M,Rcounts=None):
    m = len(child)
    if Rcounts is None:
        code = []
        for i in range(0,m,2):
            code.extend((M,child[i],child[i+1]))
        return tuple(code)
    code = []
    for c,k in zip(child,Rcounts):
        code.append(c);code.extend([M]*k)
    return tuple(code)


def main():
    rng = random.Random(2026112015)
    sources = []
    # All-height upper/lower stars of varying lengths, in every paired U phase.
    for M,extra,shift in product((6,9,12,15,18,24,30,60,90,120),(8,14,24),range(4)):
        p = (M+(M+4)//2+2)//3+extra
        m = 2*p
        child = [0]*m
        at = 0
        while at+4<=m:
            room = min(M-3,m-at-1)
            height = 3*rng.randint(1,room//3)
            child[at] = height
            at += height+1+rng.randrange(4)
        child = child[shift:]+child[:shift]
        sources.append(source_from_u(child,M))
    # A dense tiling by small stars forces the ordered-intermediate motif.
    for M,z,shift in product((6,9,12,18,30,60,90),(12,18,30),range(6)):
        code = [0,0,M,0,3,M]*z
        sources.append(tuple(code[shift:]+code[:shift]))
    # Long HHH/HLH support under even-M endpoint packing, at arbitrary heights.
    for M,extra,shift in product((6,12,18,30,60),(8,14),range(4)):
        p = (M+(M+4)//2+2)//3+extra
        code = [M,3]+[M,0,0]*(p-1)
        sources.append(tuple(code[shift:]+code[:shift]))
        m = 2*p
        child = [0]*m
        child[0] = 3
        counts = [0 if j%2==0 else 1 for j in range(m)]
        counts[m//2+(1-m//2%2)] = 3
        code = list(source_from_u(child,M,counts))
        sources.append(tuple(code[shift:]+code[:shift]))
    # The M3 end of the stated strip includes all-height alternating bases.
    for r in (3,4,6,9,12,18):
        sources.append(tuple([0,3]*r))
    words = moves = wrapped = skipped = 0
    maxima = set()
    cases = {}
    examples = []
    digest = hashlib.sha256()
    for code in sources:
        source = lift_from_code(code)
        n = len(code)
        d = [source[i]-i for i in range(n)]
        M,a = max(code),max(code[i]-d[i] for i in range(n))
        if max(d)-min(d)>n or a>(M+4)//2:
            skipped += 1
            continue
        assert not any(code[i]>max(code[(i+j)%n] for j in (1,2,3)) for i in range(n))
        row = star_capacity_word(source)
        used,crossed = check(row)
        words += 1;moves += used;wrapped += crossed;maxima.add(M)
        cases[row['case']] = cases.get(row['case'],0)+1
        digest.update(repr((source,row['path'])).encode())
        if not any(x.get('case')==row['case'] for x in examples) or M>=90 and len(examples)<12:
            examples.append(row)
    assert max(maxima)>=120 and cases.get('first_r2_core',0)>0
    report = dict(complete=True,verified_minimum_words=words,literal_moves=moves,
                  wrapped_moves=wrapped,maximum_codes=sorted(maxima),case_counts=cases,
                  skipped_outside_hypotheses=skipped,
                  verification='literal periodic outgoing code and full both-direction affine replay',
                  scope='all-height normalized star-capacity strip; universal compatible source remains open',
                  digest=digest.hexdigest(),
                  constructor_sha256=hashlib.sha256((HERE/'star_capacity_sorter.py').read_bytes()).hexdigest())
    (HERE/'star_capacity_sorter_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'star_capacity_sorter_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
