"""Independent literal checks of uniform charged banks and dense max insertion."""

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
from lifted_bank_core import TEMPLATES,bank_core_word,uniform_p311_word,uniform_p401_word
from dense_single_star import dense_single_star_word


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
    rng = random.Random(2026112017)
    counts = dict(p311_core=0,p401_core=0,bank14_core=0,bank9_core=0,p311_motif=0,p401_motif=0,
                  dense_adjacent_star=0,dense_smaller_star=0)
    moves = wrapped = 0
    examples = []
    digest = hashlib.sha256()
    for kind,item in TEMPLATES.items():
        width = len(item['base'])
        for height,extra,end in product((0,3,6,12,24),(3,7,13),(False,True)):
            n = width+extra
            core = n-2 if end else 0
            code = [rng.choice((0,0,3,6,12,21)) for _ in range(n)]
            for i,b in enumerate(item['base']):
                code[(core+i)%n] = b+height if b else 0
            packet = (core+width)%n
            for i in range(3):
                code[(packet+i)%n] = 0
            row = bank_core_word(lift_from_code(code),core,packet,kind)
            used,crossed = check(row)
            counts[kind+'_core'] += 1;moves += used;wrapped += crossed
            digest.update(repr((row['source'],row['path'])).encode())
            if not any(x.get('kind')==kind for x in examples):
                examples.append(row)
    for M,extra,end in product((3,6,9,12,24),(0,6,12),(False,True)):
        for kind,pattern,constructor in (
                ('p311',(0,M,M,M,0,M,0,M,0),uniform_p311_word),
                ('p401',(0,M,M,M,M,0,0,M),uniform_p401_word)):
            n = len(pattern)+extra
            start = n-2 if end else 0
            code = [rng.choice((0,0,3,6,12,21)) for _ in range(n)]
            for i,c in enumerate(pattern):
                code[(start+i)%n] = c
            row = constructor(lift_from_code(code),start)
            used,crossed = check(row)
            counts[kind+'_motif'] += 1;moves += used;wrapped += crossed
            digest.update(repr((row['source'],row['path'])).encode())
            if len(examples)<8 and M>=9:
                examples.append(row)
    for M,extra,end in product((6,9,12,18,30),(1,2,5),(False,True)):
        r = M+extra
        n = 2*r
        anchor = n-2 if end else 0
        for P in sorted({3,M-3,M-6} - {0}):
            code = [0]*n
            for i in range(n):
                code[(anchor+i)%n] = M if i%2==0 else (P if i==1 else 0)
            row = dense_single_star_word(lift_from_code(code),anchor)
            used,crossed = check(row)
            counts['dense_adjacent_star' if P==M-3 else 'dense_smaller_star'] += 1
            moves += used;wrapped += crossed
            digest.update(repr((row['source'],row['path'])).encode())
            if len(examples)<12:
                examples.append(row)
    report = dict(complete=True,checked_words=sum(counts.values()),counts=counts,
                  literal_moves=moves,wrapped_moves=wrapped,
                  verification='literal periodic inversion counts and four-cell target replay',
                  scope='uniform finite-bank lifting and dense single-star insertion; not arbitrary compatible closure',
                  digest=digest.hexdigest(),
                  constructor_sha256={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                                      for name in ('lifted_bank_core.py','dense_single_star.py')})
    (HERE/'lifted_bank_dense_star_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'lifted_bank_dense_star_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
