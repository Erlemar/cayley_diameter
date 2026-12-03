"""Literal wrapped affine checks of the relaxed r2 core and its source motif."""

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
from r2_core_extension import r2_core_word,r2_motif_word


def jump(w,start,direction):
    n = len(w)
    cells = [start+i for i in range(4)]
    labels = [w[i%n]+(i//n)*n for i in cells]
    if direction==1:
        change = sum(-1 if labels[0]>x else 1 for x in labels[1:])
        labels = labels[1:]+labels[:1]
    else:
        change = sum(-1 if labels[-1]<x else 1 for x in labels[:-1])
        labels = labels[-1:]+labels[:-1]
    out = list(w)
    for i,label in zip(cells,labels):
        out[i%n] = label-(i//n)*n
    return tuple(out),change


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
    return len(row['path']),sum(i+3>=n for i,_ in row['path'])


def main():
    rng = random.Random(2026112007)
    counts = dict(core=0,motif=0)
    moves = wrapped = 0
    events = {}
    examples = []
    for n,R,H,extra,end in product((6,9,12,18),(2,5,8,11,14),(0,3,6,9,12),(0,3,9),(False,True)):
        B = R+1+extra
        core = n-2 if end else 0
        packet = (core+3)%n
        code = [rng.choice((0,3,6,9,12)) for _ in range(n)]
        for j,value in enumerate((B,H,R,0,0,0)):
            code[(core+j)%n] = value
        source = lift_from_code(code)
        row = r2_core_word(source,core,packet)
        used,crossed = check(row)
        moves += used;wrapped += crossed;counts['core'] += 1
        for event in row['events']:
            events[event['kind']] = events.get(event['kind'],0)+1
        if len(examples)<8 or H==3 and R==14 and len(examples)<12:
            examples.append(row)
    for n,A,C,extra,end in product((6,9,12,18),(3,6,9,12),(3,6,9,12),(0,3,9),(False,True)):
        B = max(A,C)+extra
        start = n-2 if end else 0
        code = [rng.choice((0,3,6,9,12)) for _ in range(n)]
        for j,value in enumerate((A,0,0,B,C,0)):
            code[(start+j)%n] = value
        row = r2_motif_word(lift_from_code(code),start)
        used,crossed = check(row)
        moves += used;wrapped += crossed;counts['motif'] += 1
        for event in row['events']:
            events[event['kind']] = events.get(event['kind'],0)+1
        if len(examples)<16:
            examples.append(row)
    assert all(events.get(k,0)>0 for k in ('shift_positive_middle','shift_zero_middle',
                                          'close_positive_middle','close_zero_middle'))
    here = Path(__file__).resolve().parent
    report = dict(complete=True,checked_words=sum(counts.values()),counts=counts,
                  literal_moves=moves,wrapped_moves=wrapped,event_counts=events,
                  verification='literal periodic target rotations and full affine endpoints',
                  scope='relaxed r2 core and all-height motif; no universal source coverage',
                  constructor_sha256=hashlib.sha256((here/'r2_core_extension.py').read_bytes()).hexdigest())
    (here/'r2_core_extension_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (here/'r2_core_extension_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
