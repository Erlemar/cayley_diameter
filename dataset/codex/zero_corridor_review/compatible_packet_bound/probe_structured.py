"""Minimum compatible plateau families with no initial packet or perfect jump."""

from pathlib import Path
import json
import subprocess
import sys

sys.dont_write_bytecode = True
from probe_compatible import lift_from_code,right_code,packet_word,verify


def main():
    here = Path(__file__).resolve().parent
    rows = []
    for pattern in [(0,6,3),(0,9,3),(0,9,6),(0,6,6,3),(0,9,6,3),
                    (0,6),(0,9),(0,12)]:
        for repeats in (4,5,6,8):
            code = tuple(pattern)*repeats
            n = len(code)
            w = lift_from_code(code)
            assert tuple(right_code(w))==code
            displacement = [w[i]-i for i in range(n)]
            span = max(displacement)-min(displacement)
            if span>n:
                continue
            length,budget = sum(code),sum(code)//3+2
            assert length<=n*n//4
            path,method = packet_word(w)
            if path is None:
                answer = json.loads(subprocess.run(
                    [str(here/'solver_no_prune'),str(n),str(budget),'1000000',*map(str,w)],
                    check=True,capture_output=True,text=True).stdout)
            else:
                answer = dict(status='found',nodes=0,path=path,method=method)
            if answer['status']=='found':
                verify(w,answer['path'],budget)
            row = dict(pattern=pattern,repeats=repeats,n=n,code=code,lift=w,
                       span=span,length=length,budget=budget,**answer)
            rows.append(row)
            (here/'structured.json').write_text(json.dumps(rows,indent=2)+'\n')
            print(json.dumps({k:row[k] for k in ('pattern','repeats','n','span','length','status','nodes')}),flush=True)
            if answer['status']=='exhausted':
                print(json.dumps(dict(counterexample=True,case=row)),flush=True)
                return
    print(json.dumps(dict(completed=True,found=sum(r['status']=='found' for r in rows),
                          capped=sum(r['status']=='capped' for r in rows),
                          exhausted=sum(r['status']=='exhausted' for r in rows))),flush=True)


if __name__=='__main__':
    main()
