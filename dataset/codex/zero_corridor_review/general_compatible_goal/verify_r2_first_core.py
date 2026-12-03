"""Literal affine replay of the first-r2 core and the ordered intermediate seed."""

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
from r2_first_core import r2_first_word,ordered_intermediate_motif_word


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
    rng = random.Random(2026112013)
    counts = dict(core=0,motif=0)
    words = moves = wrapped = 0
    events = {}
    examples = []
    digest = hashlib.sha256()
    for n,R,v_extra,u_extra,end in product((6,9,12,18,31),(2,5,8,11,17),(0,3,12),(0,3,12),(False,True)):
        V = R+1+v_extra
        U = V+3+u_extra
        core = n-2 if end else 0
        packet = (core+3)%n
        code = [rng.choice((0,0,3,6,9,18)) for _ in range(n)]
        for i,value in enumerate((R,U,V,0,0,0)):
            code[(core+i)%n] = value
        row = r2_first_word(lift_from_code(code),core,packet)
        used,crossed = check(row)
        counts['core'] += 1;words += 1;moves += used;wrapped += crossed
        for event in row['events']:
            events[event['kind']] = events.get(event['kind'],0)+1
        digest.update(repr((row['source'],row['path'])).encode())
        if len(examples)<8 or R==17 and len(examples)<12:
            examples.append(row)
    for n,B,a_extra,c_extra,end in product((6,9,12,18,31),(3,6,9,15),(3,6,12),(0,3,12),(False,True)):
        A,C = B+a_extra,B+a_extra+c_extra
        start = n-2 if end else 0
        code = [rng.choice((0,0,3,6,9,18)) for _ in range(n)]
        for i,value in enumerate((0,A,0,B,C,0)):
            code[(start+i)%n] = value
        row = ordered_intermediate_motif_word(lift_from_code(code),start)
        used,crossed = check(row)
        counts['motif'] += 1;words += 1;moves += used;wrapped += crossed
        digest.update(repr((row['source'],row['path'])).encode())
        if len(examples)<16:
            examples.append(row)
    report = dict(complete=True,checked_words=words,counts=counts,literal_moves=moves,
                  wrapped_moves=wrapped,event_counts=events,
                  verification='literal periodic inversion counts and both-direction affine rotations',
                  scope='ordered first-r2 core and motif; universal compatible theorem remains open',
                  digest=digest.hexdigest(),
                  constructor_sha256=hashlib.sha256((HERE/'r2_first_core.py').read_bytes()).hexdigest())
    (HERE/'r2_first_core_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'r2_first_core_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
