"""Targeted uniform IB/IC incoming-bank-three role search.

The old quota, bank potential and waste allowance are retained. Only the
optional typed-carrier search allowance is broadened in this new run.
"""

from pathlib import Path
import hashlib
import json
import subprocess
import sys

sys.dont_write_bytecode = True
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0,str(OLD))
from charged_bucket_probe import candidates,verify
from symbolic_code_probe import UNIT

HERE = Path(__file__).resolve().parent
BANKS = tuple(tuple(tuple(p) for p in state) for state in json.loads((OLD/'bank5_mixed_states.json').read_text()))


def main():
    rows = []
    for types in ((0,4),(0,5)):
        found = None
        attempts = []
        possible = candidates(types,0,3,0,0,BANKS)
        for height in (9,12,15):
            for _,code,correction,weights,budget in possible:
                args = [str(HERE/'symbolic_role_solver'),'-6','-5',str(height),'5000','128',
                        str(200+budget),*[str(UNIT*a+b) for a,b in BANKS[0]],
                        *[str(UNIT*a+b) for a,b in code]]
                result = json.loads(subprocess.run(args,check=True,capture_output=True,text=True).stdout)
                attempts.append(dict(height=height,correction=correction,budget=budget,
                                     status=result['status'],nodes=result['nodes']))
                if result['status'] != 'found':
                    continue
                result.update(weights=weights,correction=correction,initial_code=list(map(list,code)))
                found = result
                break
            if found is not None:
                break
        row = dict(types=types,own=0,following=3,special=0,charge_position=0,
                   charge_style=BANKS,early=True,requires_zero_triple=False,
                   allowed_wrong_carriers=2,certificate=found,attempts=attempts)
        verify(row)
        rows.append(row)
        report = dict(complete=all(r['certificate'] is not None for r in rows) and len(rows)==2,
                      expected=2,checked=len(rows),found=sum(r['certificate'] is not None for r in rows),
                      kernels=rows,scope='targeted local bank roles; no cyclic language conclusion')
        (HERE/'new_pair_role_probe.json').write_text(json.dumps(report,indent=2)+'\n')
        print(json.dumps(dict(types=types,found=found is not None,
                              height=None if found is None else found['minimum_bulk'],
                              waste=None if found is None else found['waste'],
                              attempts=len(attempts),nodes=sum(a['nodes'] for a in attempts))),flush=True)
    report['solver_sha256'] = hashlib.sha256((HERE/'symbolic_role_solver').read_bytes()).hexdigest()
    (HERE/'new_pair_role_probe.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__ == '__main__':
    main()
