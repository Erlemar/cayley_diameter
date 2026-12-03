"""Independent literal checks of the four-core and maximum quotient interface."""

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
from four_carrier_core import four_core_word,four_motif_word
from alternating_maximum_stars import alternating_maximum_word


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
    rng = random.Random(2026112018)
    counts = dict(core=0,motif=0,star_insertion=0,identity_child=0)
    moves = wrapped = rotation_cases = 0
    max_stars = 0
    examples = []
    digest = hashlib.sha256()
    for n,X,extra,end,gap in product((7,8,9,12,18,31),(1,4,7,10,16),(0,3,12),(False,True),(False,True)):
        H = X+2+extra
        core = n-2 if end else 0
        packet = (core+4+(n-7 if gap else 0))%n
        code = [rng.choice((0,0,3,6,12,21)) for _ in range(n)]
        for i,c in enumerate((X,H+2,H,H+2)):
            code[(core+i)%n] = c
        for i in range(3):
            code[(packet+i)%n] = 0
        row = four_core_word(lift_from_code(code),core,packet)
        used,crossed = check(row)
        counts['core'] += 1;moves += used;wrapped += crossed
        digest.update(repr((row['source'],row['path'])).encode())
        if len(examples)<6:
            examples.append(row)
    for M,n,end in product((6,9,12,18,30),(7,9,12,24),(False,True)):
        for P in sorted({3,M-3,M-6}-{0}):
            start = n-2 if end else 0
            code = [rng.choice((0,0,3,6,12,21)) for _ in range(n)]
            for i,c in enumerate((0,M,P,M,0,M,0)):
                code[(start+i)%n] = c
            row = four_motif_word(lift_from_code(code),start)
            used,crossed = check(row)
            counts['motif'] += 1;moves += used;wrapped += crossed
            digest.update(repr((row['source'],row['path'])).encode())
            if len(examples)<10:
                examples.append(row)
    for M,extra,phase in product((6,9,12,18,30,60),(1,4,12),(0,1)):
        r = M+extra
        child = [0]*r
        at = 0
        while at+4<=r:
            room = min(M-3,r-at-1)
            P = 3*rng.randint(1,room//3)
            child[at] = P
            at += P+1
        max_stars = max(max_stars,sum(c>0 for c in child))
        code = []
        for c in child:
            code.extend((M,c))
        if phase:
            code = code[1:]+code[:1]
        row = alternating_maximum_word(lift_from_code(code))
        used,crossed = check(row)
        assert literal_code(row['quotient'])==row['quotient_code']
        assert not row['identity_child'] and row['quotient_incoming']==1 and row['word_fits_physical_upper']
        counts['star_insertion'] += 1;moves += used;wrapped += crossed
        digest.update(repr((row['source'],row['quotient'],row['path'])).encode())
        if len(examples)<14:
            examples.append(row)
    for M,extra,phase in product((3,6,9,12,18),(0,1,4),(0,1)):
        r = M+extra
        code = [M,0]*r
        if phase:
            code = code[1:]+code[:1]
        row = alternating_maximum_word(lift_from_code(code))
        used,crossed = check(row)
        assert row['identity_child'] and row['quotient_incoming']==0
        rotation_cases += row['rotation_uses_another_minimum_lift']
        counts['identity_child'] += 1;moves += used;wrapped += crossed
        digest.update(repr((row['source'],row['path'])).encode())
    assert max_stars>=2 and rotation_cases>0
    report = dict(complete=True,checked_words=sum(counts.values()),counts=counts,
                  literal_moves=moves,wrapped_moves=wrapped,maximum_quotient_stars=max_stars,
                  balanced_rotation_identity_cases=rotation_cases,
                  verification='literal periodic codes, exact minimum quotient interface and full target replay',
                  scope='seven-cell motif/four-core and alternating maximum insertion; arbitrary nonalternating rows remain open',
                  digest=digest.hexdigest(),
                  constructor_sha256={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                                      for name in ('four_carrier_core.py','alternating_maximum_stars.py')})
    (HERE/'four_core_alternating_stars_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'four_core_alternating_stars_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
