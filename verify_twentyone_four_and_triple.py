"""Prepare and run the sparse odd four-plus-one-triple frontier at a selected displacement."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_twelve_packets import GRAPH_DIGESTS,file_hash
from verify_twentyone_two_runs import representatives

PILOTS={(7,4,7):(0,0,0,0,0),(7,18,14):(2133734400,84,58440,0,0),
        (7,4,8):(25866086400,297,65281,0,0)}


def run(shift,graphs,tables,workers,output,pilot,pending):
    keys=[k for k in representatives(37,4,3) if k[0]==shift]
    assert len(keys)=={7:61,8:63,9:64,10:65}[shift]
    if pilot:keys=[k for k in keys if k in PILOTS]
    if pending:keys=[k for k in keys if k not in PILOTS]
    if not graphs:
        for key in keys:print(*key)
        return
    graph=graphs.resolve()/'priority-projected37'
    assert (file_hash(graph),file_hash(Path(str(graph)+'.bin')))==GRAPH_DIGESTS[37]
    output.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory() as tmp:
        work=Path(tmp);program,env=build_physical_search(tables,work,'verify_twentyone_two_runs.cpp')
        def one(key):
            filename=output/('placement-'+'-'.join(map(str,key))+'.txt')
            def inspect(body):
                lines=body.splitlines()
                assert lines and all(s.startswith(('Pair ','OPEN ')) for s in lines)
                row=lines[-1].split()
                assert row[:2]==['Pair','37'] and tuple(map(int,row[2:5]))==key
                assert row[5::2]==['raw','masks','visits','terminals','open']
                stats=tuple(map(int,row[6::2]))
                assert 0<=stats[4]<=stats[3]<=stats[2] and stats[4]==len(lines)-1
                if key in PILOTS:assert stats==PILOTS[key]
                return stats
            if filename.exists():
                stats=inspect(filename.read_text())
            else:
                result=subprocess.run([program,'37',graph,'4','3','--four-three-domains'],
                                      input=' '.join(map(str,key))+'\n',stdout=subprocess.PIPE,
                                      stderr=subprocess.DEVNULL,env=env,cwd=work,text=True,check=True)
                # The native physical libraries may announce their fixed local table sizes on stdout.
                body=''.join(l+'\n' for l in result.stdout.splitlines() if l.startswith(('Pair ','OPEN ')))
                stats=inspect(body)
                tmpfile=filename.with_suffix('.part')
                tmpfile.write_text(body);tmpfile.replace(filename)
            print(*key,*stats,flush=True)
        with ThreadPoolExecutor(workers) as pool:list(pool.map(one,keys))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--shift',type=int,choices=(7,8,9,10),default=7)
    p.add_argument('--graphs',type=Path);p.add_argument('--tables',type=Path)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--output',type=Path)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--pilot',action='store_true')
    mode.add_argument('--pending',action='store_true',help='Omit the three published control rows.')
    a=p.parse_args()
    if bool(a.graphs)!=bool(a.tables) or (a.graphs and not a.output) or a.workers<1:
        p.error('For a physical search specify graphs, tables, output directory and positive worker count.')
    if a.pilot and a.shift!=7:p.error('All three controls have four-displacement seven.')
    run(a.shift,a.graphs,a.tables,a.workers,a.output,a.pilot,a.pending)
