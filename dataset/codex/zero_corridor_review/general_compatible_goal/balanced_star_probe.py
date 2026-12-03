"""Exact fixed-lift diagnostic for a dense inserted max row above one child star.

A cap is inconclusive. Sources are checked literally and minimum range is
required; no physical upper/lower statement follows from a fixed result.
"""

from pathlib import Path
import hashlib
import json
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from verify_zero_corridor import literal_code
from verify_r2_core_extension import jump
from clipping_factor import lift_from_code


def main():
    binary = HERE.parent/'compatible_packet_bound'/'solver_no_prune'
    rows = []
    for n in (14,16):
        code = [6 if i%2==0 else (3 if i==1 else 0) for i in range(n)]
        source = lift_from_code(code)
        assert literal_code(source)==code
        d = [source[i]-i for i in range(n)]
        assert max(d)-min(d)<=n
        E = sum(code)
        budget = E//3+2
        native = json.loads(subprocess.run([str(binary),str(n),str(budget),'5000000',
                                           *map(str,source)],check=True,capture_output=True,text=True).stdout)
        row = dict(n=n,source=source,code=code,E=E,incoming_maximum=max(code[i]-d[i] for i in range(n)),
                   range=max(d)-min(d),budget=budget,**native)
        if native['status']=='found':
            state = source
            changes = []
            for i,direction in native['path']:
                state,change = jump(state,i,direction)
                changes.append(change)
            assert state==tuple(range(n)) and len(native['path'])<=budget
            row.update(changes=changes,waste=3*len(native['path'])-E)
        rows.append(row)
        (HERE/'balanced_star_probe.json').write_text(json.dumps(dict(rows=rows,complete=False),indent=2)+'\n')
        print(json.dumps({k:row[k] for k in ('n','E','range','budget','status','nodes')}),flush=True)
    report = dict(complete=True,rows=rows,
                  solver_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                  scope='two fixed-lift diagnostics; cap inconclusive, no physical diameter claim')
    (HERE/'balanced_star_probe.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(complete=True,statuses=[r['status'] for r in rows])),flush=True)


if __name__=='__main__':
    main()
