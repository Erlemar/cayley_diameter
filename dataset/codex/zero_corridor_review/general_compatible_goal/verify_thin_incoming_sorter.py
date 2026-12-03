"""Literal replay of the run-two grammar and the incoming-four theorem."""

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
from binary_run_two_sorter import binary_run_two_word,positive_runs
from thin_incoming_sorter import thin_incoming_word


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
    rng = random.Random(2026112012)
    cases = {}
    binary_sources = thin_sources = literal_moves = wrapped = 0
    examples = []
    digest = hashlib.sha256()
    for n in range(6,15):
        for bits in product((0,3),repeat=n):
            if not any(bits) or 0 not in bits or bits!=min(bits[i:]+bits[:i] for i in range(n)):
                continue
            if any(all(bits[(i+j)%n]==0 for j in range(3)) for i in range(n)):
                continue
            if any(length>2 for _,length in positive_runs(bits)):
                continue
            for M in (3,6,12):
                code = [M if c else 0 for c in bits]
                source = lift_from_code(code)
                row = binary_run_two_word(source)
                used,crossed = check(row)
                binary_sources += 1;literal_moves += used;wrapped += crossed
                cases[row['case']] = cases.get(row['case'],0)+1
                digest.update(repr((source,row['path'])).encode())
                if not any(x.get('case')==row['case'] for x in examples):
                    examples.append(row)
    thin_cases = {}
    for n in range(6,15):
        for bits in product((0,3),repeat=n):
            if not any(bits) or 0 not in bits or bits!=min(bits[i:]+bits[:i] for i in range(n)):
                continue
            source = lift_from_code(bits)
            d = [source[i]-i for i in range(n)]
            a = max(c-d[i] for i,c in enumerate(bits))
            if max(d)-min(d)>n or a>4:
                continue
            row = thin_incoming_word(source)
            used,crossed = check(row)
            thin_sources += 1;literal_moves += used;wrapped += crossed
            thin_cases[row['case']] = thin_cases.get(row['case'],0)+1
            digest.update(repr((source,row['path'])).encode())
    # Arbitrary initial heights in a low incoming strip, with no initial packet.
    largest_code = 0
    for r,M,shift in product((6,12,24,40),(6,12,30,60,90),(0,1)):
        n = 3*r
        code = [0]*n
        for i in range(r):
            code[3*i] = 3
        code[0] = M
        source = lift_from_code(code)
        d = [source[i]-i for i in range(n)]
        if max(d)-min(d)>n or max(code[i]-d[i] for i in range(n))>4:
            continue
        if shift:
            code = code[-2:]+code[:-2]
            source = lift_from_code(code)
        row = thin_incoming_word(source)
        used,crossed = check(row)
        thin_sources += 1;literal_moves += used;wrapped += crossed
        largest_code = max(largest_code,M)
        thin_cases[row['case']] = thin_cases.get(row['case'],0)+1
        if len(examples)<12:
            examples.append(row)
    # Exercise the height-six normal form itself at every cyclic placement.
    for r,shift in product((3,4,6,9),range(6)):
        code = [6,0,0]*r
        code = code[shift%len(code):]+code[:shift%len(code)]
        source = lift_from_code(code)
        row = thin_incoming_word(source)
        used,crossed = check(row)
        thin_sources += 1;literal_moves += used;wrapped += crossed
        thin_cases[row['case']] = thin_cases.get(row['case'],0)+1
    assert largest_code>=90
    assert all(cases.get(k,0)>0 for k in ('alternating','two_run_then_single_zero',
               'isolated_then_double_zero','one_run_then_two_run','two_run_then_double_zero'))
    assert thin_cases.get('height_six_thin_pair',0)>0
    assert thin_cases.get('height_three_perfect_run',0)>0
    report = dict(complete=True,binary_run_two_sources=binary_sources,
                  minimum_incoming_four_sources=thin_sources,literal_moves=literal_moves,
                  wrapped_moves=wrapped,binary_case_counts=cases,thin_case_counts=thin_cases,
                  maximum_initial_code=largest_code,
                  verification='literal periodic inversion counts and both-direction affine replay',
                  scope='complete run-two domain and incoming-four theorem; universal compatible bound remains open',
                  digest=digest.hexdigest(),
                  constructor_sha256={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                                      for name in ('binary_run_two_sorter.py','thin_incoming_sorter.py')})
    (HERE/'thin_incoming_sorter_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'thin_incoming_sorter_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
