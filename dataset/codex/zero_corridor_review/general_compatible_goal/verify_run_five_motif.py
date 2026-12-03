"""Independent literal periodic replay of the all-height run-five word."""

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
from run_five_motif import run_five_word


def main():
    rng = random.Random(2026112019)
    words = moves = wrapped = 0
    examples = []
    digest = hashlib.sha256()
    for M,n,end in product((3,6,9,12,18,30),(9,12,18,31,60),(False,True)):
        start = n-2 if end else 0
        code = [rng.choice((0,0,3,6,12,21)) for _ in range(n)]
        for i,c in enumerate((M,M,M,M,M,0,0,M,0)):
            code[(start+i)%n] = c
        source = lift_from_code(code)
        row = run_five_word(source,start)
        assert literal_code(source)==code
        state = source
        for (i,d),expected in zip(row['path'],row['changes']):
            state,change = jump(state,i,d)
            assert change==expected
        assert state==tuple(range(n)) and 3*len(row['path'])-sum(code)==6
        words += 1;moves += len(row['path']);wrapped += sum(i+3>=n for i,_ in row['path'])
        digest.update(repr((source,row['path'])).encode())
        if len(examples)<10:
            examples.append(row)
    report = dict(complete=True,checked_words=words,literal_moves=moves,wrapped_moves=wrapped,
                  maximum_local_height=30,maximum_period=60,
                  verification='literal periodic inversion counts and exact both-direction target replay',
                  scope='all-height run-five motif; no universal compatible or diameter claim',
                  digest=digest.hexdigest(),
                  constructor_sha256=hashlib.sha256((HERE/'run_five_motif.py').read_bytes()).hexdigest())
    (HERE/'run_five_motif_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'run_five_motif_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
