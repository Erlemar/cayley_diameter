"""Actual D/parity gates for high-length strict maximum-row sources."""
from pathlib import Path
import argparse
import json
import subprocess
import time
from probe_strict_sources import source,literal_replay,compositions,rotate_min

HERE=Path(__file__).resolve().parent


def matchings(points):
    if not points:
        yield ()
        return
    a=points[0]
    for split in range(1,len(points),2):
        b=points[split]
        for left in matchings(points[1:split]):
            for right in matchings(points[split+1:]):
                yield ((a,b),)+left+right


def canonical_lift(w):
    n=len(w)
    return min(tuple(w[(i+r)%n]+((i+r)//n)*n-r for i in range(n)) for r in range(n))


def instances(mode,n):
    if mode=='binary':
        for M in sorted({(n-1)//2,n//2}):
            m=M+1
            tau=tuple(list(range(1,m))+[0])
            gaps={rotate_min(g) for g in compositions(n-m,m)}
            for g in sorted(gaps,key=lambda x:(max(x),sum(y*y for y in x),x)):
                yield source(tau,g)
    else:
        assert n%2==1
        m=n-1
        M=m//2
        seen=set()
        for edges in matchings(tuple(range(m))):
            tau=[None]*m
            for a,b in edges:tau[a]=b;tau[b]=a
            for gap in range(m):
                gaps=[0]*m;gaps[gap]=1
                row=source(tuple(tau),tuple(gaps))
                assert row['E']==M*M and row['q']==M
                key=canonical_lift(row['source'])
                if key in seen:continue
                seen.add(key)
                yield row


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--mode',choices=('binary','noncrossing_matching'),default='noncrossing_matching')
    parser.add_argument('--n',type=int,default=15)
    parser.add_argument('--cap',type=int,default=250000)
    args=parser.parse_args()
    checks=[];counts={};start=time.monotonic()
    output=HERE/('actual_'+args.mode+'_n'+str(args.n)+'.json')
    for row in instances(args.mode,args.n):
        assert row['n']>=15 and row['E']>=row['n']
        cap=row['D']-(row['D']-row['E'])%2
        row['actual_move_cap']=cap
        command=[str(HERE/'strict_lift_solver'),str(row['n']),str(cap),str(args.cap),*map(str,row['source'])]
        result=json.loads(subprocess.run(command,capture_output=True,text=True,check=True).stdout)
        row['search']=result
        if result['status']=='found':
            row['waste']=literal_replay(row,result['path'],3*cap-row['E'])
            assert len(result['path'])<=cap
        checks.append(row)
        status=result['status'];counts[status]=counts.get(status,0)+1
        report=dict(complete=False,mode=args.mode,n=args.n,checked=len(checks),counts=counts,checks=checks,
                    elapsed=time.monotonic()-start,node_cap=args.cap,
                    scope='actual D/parity fixed-source gate for E>=n,n>=15; finite only')
        if len(checks)%20==0 or status!='found':
            output.write_text(json.dumps(report,indent=2)+'\n')
            print(json.dumps({k:v for k,v in report.items() if k!='checks'}),flush=True)
        if status=='exhausted':
            (HERE/'actual_cap_fixed_source_counterexample.json').write_text(json.dumps(row,indent=2)+'\n')
            break
    report['complete']=True
    output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'}),flush=True)


if __name__=='__main__':main()
