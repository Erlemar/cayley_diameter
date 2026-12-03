"""Run the optional 21-site relative-travel extension or its previously proved control."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import os
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_relative_travel import authenticate
from verify_twentyone_tight_rings import HERE,build


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('case',choices=('winding-five','balanced-sixteen','winding-three-control'))
    parser.add_argument('work',type=Path)
    parser.add_argument('--graphs',required=True,type=Path)
    parser.add_argument('--tables',required=True,type=Path)
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    if args.workers<1:
        parser.error('Use a positive worker count.')
    work=args.work.resolve()/args.case
    work.mkdir(exist_ok=True,parents=True)
    graphs,tables=args.graphs.resolve(),args.tables.resolve()
    authenticate(graphs,tables)
    with TemporaryDirectory(dir=work) as tmp:
        scratch=Path(tmp)
        if args.case=='balanced-sixteen':
            generator=build('verify_twentyone_relative_travel',scratch)
            arguments=['16','16']
        else:
            generator=build('verify_twentyone_low_winding',scratch)
            arguments=['5' if args.case=='winding-five' else '3','15']
        screen=build('verify_twentyone_tight_destinations',scratch)
        pricer=build('verify_twentyone_walk_terminals',scratch)
        boards=scratch/'boards'
        summary=subprocess.check_output([generator,*arguments,boards],text=True)
        (work/'generation.txt').write_text(summary)
        shards=[]
        lines=0
        with boards.open() as inp:
            for line in inp:
                if lines%100000==0:
                    if shards:
                        out.close()
                    path=scratch/f'shard-{len(shards):05d}'
                    shards.append(path)
                    out=path.open('w')
                out.write(line)
                lines+=1
            if shards:
                out.close()
        rows=[s.split() for s in summary.splitlines()]
        expected=(sum(int(r[-1]) for r in rows) if args.case=='balanced-sixteen'
                  else int(rows[0][-3]))
        assert lines==expected
        def price_shard(job):
            index,cap=job
            prefix=work/f'shard-{index:05d}-{cap}'
            terms=scratch/f'terms-{index}-{cap}'
            result=subprocess.check_output([screen,str(cap),graphs,shards[index],terms,'--all-populations'],text=True)
            prefix.with_suffix('.screen').write_text(result)
            rows=[list(map(int,x.split())) for x in result.splitlines()]
            assert len(rows)==20 and all(r[:2]==[cap,i] for i,r in enumerate(rows,1))
            total=[sum(col) for col in zip(*(r[2:] for r in rows))]
            paid=unpriced=0
            audit=prefix.with_suffix('.prices')
            if total[-1]:
                with terms.open() as src,audit.open('w') as dest:
                    run=subprocess.run([pricer,HERE/'shortened_grid_profiles.txt',tables,str(cap),'--phase-column'],
                                       stdin=src,stdout=dest,text=True)
                assert run.returncode in (0,1)
                listed=0
                with audit.open() as f:
                    for entry in f:
                        if entry.startswith('Root '):
                            costs=list(map(int,entry.split()[2:]))
                            assert len(costs)==6
                            paid+=sum(costs[:-1])
                            unpriced+=costs[-1]
                        if entry.startswith('Open '):
                            listed+=1
                assert listed==unpriced and run.returncode==bool(unpriced)
            else:
                audit.write_text('')
            assert paid+unpriced==total[-1]
            return cap,sum(total),paid,unpriced
        jobs=[(i,cap) for i in range(len(shards)) for cap in (37,38)]
        with ThreadPoolExecutor(args.workers) as pool:
            results=list(pool.map(price_shard,jobs))
        assert sum(row[1] for row in results)==21*lines
        record={'case':args.case,'generated':lines,'phases':21*lines,
                'physical_terminals':sum(row[2]+row[3] for row in results),
                'open':sum(row[3] for row in results)}
        if args.case=='winding-three-control':
            assert (lines,record['physical_terminals'],record['open'])==(16330,21032,0)
        report=json.dumps(record,indent=2)+'\n'
        path=work/'summary.json'
        temporary=work/f'.summary-{os.getpid()}'
        temporary.write_text(report)
        temporary.replace(path)
        print(report,flush=True)
        if record['open']:
            raise SystemExit(1)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
