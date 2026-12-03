"""Literal affine replay of the R4 motif and the five-cell charged core."""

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
from incoming_five_run_four import five_core_word,incoming_five_run_four_word


def check(row):
    source = tuple(row['source'])
    state = source
    code = literal_code(source)
    assert code==row['source_code']
    for (i,d),expected in zip(row['path'],row['changes']):
        state,change = jump(state,i,d)
        assert change==expected
    assert state==tuple(range(len(source)))
    assert 3*len(row['path'])-sum(code)==row['waste']
    return len(row['path']),sum(i+3>=len(source) for i,_ in row['path'])


def main():
    rng = random.Random(2026112016)
    counts = dict(core=0,motif=0,periodic=0)
    words = moves = wrapped = 0
    examples = []
    digest = hashlib.sha256()
    for n,H,end in product((8,9,12,18,31),(4,7,10,16,31),(False,True)):
        core = n-2 if end else 0
        code = [rng.choice((0,0,3,6,9,18)) for _ in range(n)]
        for i,value in enumerate((1,1,1,H,1,0,0,0)):
            code[(core+i)%n] = value
        row = five_core_word(lift_from_code(code),core,(core+5)%n)
        used,crossed = check(row)
        counts['core'] += 1;words += 1;moves += used;wrapped += crossed
        digest.update(repr((row['source'],row['path'])).encode())
        if len(examples)<8:
            examples.append(row)
    for n,end in product((8,9,12,18,31,60),(False,True)):
        start = n-2 if end else 0
        code = [rng.choice((0,0,3,6,9,18)) for _ in range(n)]
        for i,value in enumerate((0,3,3,3,3,0,0,3)):
            code[(start+i)%n] = value
        row = incoming_five_run_four_word(lift_from_code(code),start)
        used,crossed = check(row)
        counts['motif'] += 1;words += 1;moves += used;wrapped += crossed
        digest.update(repr((row['source'],row['path'])).encode())
        if len(examples)<12:
            examples.append(row)
    for k in (1,2,3,4,6,9,12,18,30):
        code = [0,3,3,3,3,0,0,3]*k
        row = incoming_five_run_four_word(lift_from_code(code),0)
        used,crossed = check(row)
        assert used==5*k+2
        counts['periodic'] += 1;words += 1;moves += used;wrapped += crossed
        digest.update(repr((row['source'],row['path'])).encode())
    report = dict(complete=True,checked_words=words,counts=counts,literal_moves=moves,
                  wrapped_moves=wrapped,
                  verification='literal periodic inversion counts and four-cell target rotations',
                  scope='R4 motif and charged-five core; full incoming5 covered only after separate assembly',
                  digest=digest.hexdigest(),
                  constructor_sha256=hashlib.sha256((HERE/'incoming_five_run_four.py').read_bytes()).hexdigest())
    (HERE/'incoming_five_run_four_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'incoming_five_run_four_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
