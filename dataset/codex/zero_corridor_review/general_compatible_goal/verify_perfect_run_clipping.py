"""Independent literal checks of the general perfect run-clipping prefix."""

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
from perfect_run_clipping import perfect_run_clipping,lift_from_code


def main():
    rng = random.Random(2026112011)
    words = moves = wrapped = minimum = 0
    sides = {}
    examples = []
    digest = hashlib.sha256()
    for length,extra,side,end,heights in product((3,6,9,18,36),(3,7,13),('before','after'),(False,True),('binary','mixed')):
        n = length+extra
        start = n-2 if end else 1
        code = [rng.choice((0,0,0,3,6,9,12)) for _ in range(n)]
        for i in range(length):
            code[(start+i)%n] = 3 if heights=='binary' else rng.choice((3,6,9,12))
        code[(start-1)%n] = code[(start+length)%n] = 0
        if side=='before':
            code[(start-2)%n] = 0
        else:
            code[(start+length+1)%n] = 0
            if extra>3:
                code[(start-2)%n] = 3
        if heights=='binary':
            code = [3 if c else 0 for c in code]
        source = lift_from_code(code)
        row = perfect_run_clipping(source,start,length)
        assert literal_code(source)==code
        state = source
        for i,d in row['path']:
            state,change = jump(state,i,d)
            assert change==-3
        assert state==row['remainder']
        after = literal_code(state)
        assert after==[max(code[(i-3)%n]-3,0) for i in range(n)]
        assert all(c%3==0 for c in after)
        assert 3*len(row['path'])==sum(code)-sum(after)
        d = [source[i]-i for i in range(n)]
        if max(d)-min(d)<=n:
            e = [state[i]-i for i in range(n)]
            assert max(e)-min(e)<=n
            minimum += 1
        words += 1;moves += len(row['path']);wrapped += sum(i+3>=n for i,_ in row['path'])
        sides[row['run_side']] = sides.get(row['run_side'],0)+1
        digest.update(repr((source,start,length,row['path'],state)).encode())
        if len(examples)<8 or length==36 and len(examples)<12:
            examples.append(row)
    assert all(sides.get(k,0)>0 for k in ('double_zero_before','double_zero_after'))
    report = dict(complete=True,verified_prefixes=words,literal_moves=moves,
                  wrapped_moves=wrapped,minimum_sources=minimum,side_counts=sides,
                  maximum_run=36,maximum_period=49,
                  verification='literal periodic target rotations and outgoing inversion counts',
                  scope='zero-cost general reduction for a support criterion; not universal coverage',
                  digest=digest.hexdigest(),
                  constructor_sha256=hashlib.sha256((HERE/'perfect_run_clipping.py').read_bytes()).hexdigest())
    (HERE/'perfect_run_clipping_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'perfect_run_clipping_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
