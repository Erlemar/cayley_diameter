"""Retry the unresolved 24-cell compatible plateau with independent replay."""

from pathlib import Path
import json
import subprocess
import sys

sys.dont_write_bytecode = True
from probe_compatible import lift_from_code,right_code,verify


def main():
    here = Path(__file__).resolve().parent
    code = (0,9,3)*8
    w = lift_from_code(code)
    n,length,budget = len(w),sum(code),sum(code)//3+2
    assert tuple(right_code(w))==code
    displacement = [w[i]-i for i in range(n)]
    assert max(displacement)-min(displacement)<=n
    rows = []
    for binary,cap in [('solver_pruned',2000000),('solver_no_prune',5000000)]:
        answer = json.loads(subprocess.run([str(here/binary),str(n),str(budget),str(cap),*map(str,w)],
                                           check=True,capture_output=True,text=True).stdout)
        row = dict(n=n,code=code,lift=w,length=length,budget=budget,binary=binary,cap=cap,**answer)
        rows.append(row)
        if answer['status']=='found':
            verify(w,answer['path'],budget)
        (here/'plateau_retry.json').write_text(json.dumps(rows,indent=2)+'\n')
        print(json.dumps({k:row[k] for k in ('binary','cap','status','nodes','component_prunes','color_prunes')}),flush=True)
        if answer['status']=='found':
            break
        if binary=='solver_no_prune' and answer['status']=='exhausted':
            print(json.dumps(dict(counterexample=True,case=row)),flush=True)


if __name__=='__main__':
    main()
