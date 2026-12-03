"""Independent periodic replay of the ordered r1 pair and its compatible seeds."""

from itertools import product
from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
sys.path.insert(0,'/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from affine_code_three_probe import lift_from_code
from verify_zero_corridor import literal_code
from verify_r2_core_extension import jump
from r1_pair_core import r1_pair_word,r1_pair_motif_word,constant_330_word


def check(row):
    source = tuple(row['source'])
    state = source
    n = len(source)
    code = literal_code(source)
    assert code==row['source_code']
    assert sum(source)==n*(n-1)//2 and sorted(x%n for x in source)==list(range(n))
    for (i,d),expected in zip(row['path'],row['changes']):
        state,change = jump(state,i,d)
        assert change==expected
    assert state==tuple(range(n))
    assert 3*len(row['path'])-sum(code)==row['waste']
    displacement = [source[i]-i for i in range(n)]
    return len(row['path']),sum(i+3>=n for i,_ in row['path']),max(displacement)-min(displacement)<=n


def main():
    rng = random.Random(2026112009)
    counts = dict(core=0,motif=0,constant_330=0)
    moves = wrapped = minimum = 0
    events = {}
    examples = []
    for n,V,extra,end,gap in product((5,6,9,12,18,31),(1,4,7,10,13,19),(0,3,12),(False,True),(0,1)):
        U = V+3+extra
        core = n-1 if end else 0
        packet = (core+2+(n-5 if gap else 0))%n
        code = [rng.choice((0,3,6,12,21)) for _ in range(n)]
        for j,value in enumerate((U,V)):
            code[(core+j)%n] = value
        for j in range(3):
            code[(packet+j)%n] = 0
        row = r1_pair_word(lift_from_code(code),core,packet)
        used,crossed,is_minimum = check(row)
        moves += used;wrapped += crossed;minimum += is_minimum;counts['core'] += 1
        for event in row['events']:
            events[event['kind']] = events.get(event['kind'],0)+1
        if len(examples)<8 or V==19 and len(examples)<12:
            examples.append(row)
    for n,A,extra,end in product((5,6,9,12,18,31),(3,6,9,12,18),(0,3,12),(False,True)):
        B = A+extra
        start = n-2 if end else 0
        code = [rng.choice((0,3,6,12,21)) for _ in range(n)]
        for j,value in enumerate((0,A,0,0,B)):
            code[(start+j)%n] = value
        row = r1_pair_motif_word(lift_from_code(code),start)
        used,crossed,is_minimum = check(row)
        moves += used;wrapped += crossed;minimum += is_minimum;counts['motif'] += 1
        for event in row['events']:
            events[event['kind']] = events.get(event['kind'],0)+1
        if len(examples)<16:
            examples.append(row)
    for M,z in product((3,6,9,12,18),(2,3,4,6,9,12,18)):
        row = constant_330_word(lift_from_code([0,M,M]*z))
        used,crossed,is_minimum = check(row)
        moves += used;wrapped += crossed;minimum += is_minimum;counts['constant_330'] += 1
        if M==3 and z==9 or M==9 and z==12:
            examples.append(row)
    assert events.get('shift_pair',0)>0 and events.get('close_pair',0)>0
    here = Path(__file__).resolve().parent
    report = dict(complete=True,checked_words=sum(counts.values()),counts=counts,
                  literal_moves=moves,wrapped_moves=wrapped,minimum_sources=minimum,
                  event_counts=events,
                  verification='literal periodic target rotations and full affine endpoints',
                  scope='ordered r1 pair and stated all-height motifs; universal compatible bound remains open',
                  constructor_sha256=hashlib.sha256((here/'r1_pair_core.py').read_bytes()).hexdigest())
    (here/'r1_pair_core_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (here/'r1_pair_core_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
