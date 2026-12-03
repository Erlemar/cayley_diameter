"""Independent literal check of the assembled complete incoming-five sorter."""

from itertools import product
from pathlib import Path
import hashlib
import json
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from verify_zero_corridor import literal_code
from verify_r2_core_extension import jump
from clipping_factor import lift_from_code
from incoming_five_sorter import incoming_five_word


def check(row):
    source = tuple(row['source'])
    state = source
    code = literal_code(source)
    n = len(source)
    assert code==row['source_code']
    d = [source[i]-i for i in range(n)]
    assert max(d)-min(d)<=n and max(code[i]-d[i] for i in range(n))<=5
    for (i,direction),expected in zip(row['path'],row['changes']):
        state,change = jump(state,i,direction)
        assert change==expected
    assert state==tuple(range(n))
    assert 3*len(row['path'])-sum(code)==row['waste']<=6
    return len(row['path']),sum(i+3>=n for i,_ in row['path'])


def main():
    sources = []
    enumeration = 0
    for n in range(6,17):
        for code in product((0,3),repeat=n):
            if not any(code) or 0 not in code or code!=min(code[i:]+code[:i] for i in range(n)):
                continue
            source = lift_from_code(code)
            d = [source[i]-i for i in range(n)]
            if max(d)-min(d)>n or max(code[i]-d[i] for i in range(n))>5:
                continue
            sources.append(source);enumeration += 1
    for kind in ('normalized_m6_incoming_five','thin_incoming_sorter'):
        rows = json.loads((HERE/(kind+'_examples.json')).read_text())
        for row in rows:
            source = tuple(row['source'])
            n = len(source)
            code = literal_code(source)
            d = [source[i]-i for i in range(n)]
            if max(d)-min(d)<=n and max(code[i]-d[i] for i in range(n))<=5:
                sources.append(source)
    for r,shift in product((5,6,9,12,18),range(3)):
        code = [9,0,0]*r
        code = code[shift:]+code[:shift]
        sources.append(lift_from_code(code))
    for k in (1,2,3,4,6,9,12,18,30):
        for pattern in ((0,3,3,3,0,3,0,3),(0,3,3,3,3,0,0,3),(0,3,3,3,3,0,3,0)):
            sources.append(lift_from_code(list(pattern)*k))
    for M in (30,60,90):
        code = [3,0,0]*40
        code[0] = M
        sources.append(lift_from_code(code))
    words = moves = wrapped = 0
    cases = {}
    examples = []
    largest_initial = 0
    digest = hashlib.sha256()
    for source in sources:
        row = incoming_five_word(source)
        used,crossed = check(row)
        words += 1;moves += used;wrapped += crossed
        largest_initial = max(largest_initial,max(row['source_code']))
        cases[row['case']] = cases.get(row['case'],0)+1
        digest.update(repr((source,row['path'])).encode())
        if not any(x['case']==row['case'] for x in examples):
            examples.append(row)
    assert cases.get('run_four_core',0)>0 and cases.get('p311_six_core',0)>0
    assert cases.get('small_p311_boundary',0)>0 and cases.get('height_nine_pair',0)>0
    report = dict(complete=True,verified_minimum_words=words,
                  complete_binary_cyclic_classes_n6_through_n16=enumeration,
                  literal_moves=moves,wrapped_moves=wrapped,case_counts=cases,
                  maximum_initial_code=largest_initial,
                  verification='literal periodic inversion counts and independent both-direction target replay',
                  scope='complete incoming-five theorem; incoming-unbounded compatible source remains open',
                  digest=digest.hexdigest(),
                  constructor_sha256=hashlib.sha256((HERE/'incoming_five_sorter.py').read_bytes()).hexdigest())
    (HERE/'incoming_five_sorter_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'incoming_five_sorter_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
