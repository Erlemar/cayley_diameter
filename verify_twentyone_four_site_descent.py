"""Compare physical four-site descent against all labeled boards on a seven-site circle."""
from itertools import permutations
import struct
import subprocess

from verify_twentyone_three_omissions import read_triples
from verify_twentyone_sliding_windows import read_graph
from wrapped4_single_site import turn


def read_rows(path,n,keep=None,output=None):
    h=n//2; result=set();blocks=[]
    with path.open('rb') as file:
        header=file.read(8);assert struct.unpack('=II',header)==(0x57344d4b,n)
        while key:=file.read(4):
            m,=struct.unpack('=I',key); data=file.read(2*h*h*(h+1))
            if keep is not None and m not in keep: continue
            blocks.append(key+data)
            red=[i for i in range(n) if m>>i&1];blue=[i for i in range(n) if not m>>i&1]
            it=iter(struct.unpack('='+str(h*h*(h+1))+'H',data))
            for a in red:
                for b in red:
                    for z in blue:
                        choices=next(it)
                        result.update((m,a,b,c,z) for j,c in enumerate(blue) if choices>>j&1)
    if output is not None:output.write_bytes(header+b''.join(blocks))
    return result


def controls(work,program,closure=False):
    n,h=7,3
    def chart(board,o):
        p=tuple((board[(o+i)%n]-o)%n for i in range(n))
        return sum(1<<x for x in p[:h]),p[0],p[h-1],p[h],p[-1]
    def triple(q):
        return q[0],q[1],q[3],q[4]
    def moved(q,g):
        return (sum(1<<g[i] for i in range(n) if q[0]&(1<<i)),*(g[i] for i in q[1:]))
    moves=[]
    for j in range(n):
        for s in (-1,1):
            g=list(range(n));turn(g,j,4,s);moves.append(g)
    boards=list(permutations(range(n)));previous=None
    successor={}
    for p in boards:
        q=chart(p,0);r=triple(chart(p,h))
        assert successor.setdefault(q,r)==r
    for cap in (2,3,4):
        graph=work/f'triple-small-graph-{cap}'; ts=work/f'triple-small-states-{cap}'
        raw=work/f'quad-small-raw-{cap}';dest=work/f'quad-small-final-{cap}'
        edges=read_graph(graph);live={m for m,(steps,ends) in edges.items() if steps}
        marks=read_rows(work/f'physical-marks-{cap}',n,live,raw)
        good=read_triples(ts)
        def allowed(board):
            t=chart(board,0);m,a,b,c,z=t
            return (t in marks and edges[m][0]&(1<<z) and edges[m][1][a]&(1<<b)
                and triple(t) in good and triple(chart(board,h)) in good)
        before={chart(p,0) for p in boards if allowed(p) and allowed(tuple((h-1-p[(h-1-i)%n])%n for i in range(n)))}
        after={q for q in before if previous is None or all(moved(q,g) in previous for g in moves)}
        cmd=[program,*(['--closure'] if closure else []),str(n),graph,raw,work/f'physical-edges-{cap}',ts,dest]
        if previous is not None:cmd.extend([work/f'triple-small-graph-{cap-1}',work/f'quad-small-final-{cap-1}'])
        lines=subprocess.check_output(cmd,text=True).splitlines()
        fields=lines[0].split()
        assert (int(fields[4]),int(fields[9]))==(len(before),len(after))
        if closure:
            for line in lines[1:-1]:
                junctions={triple(q) for q in after}&{successor[q] for q in after}
                new={q for q in after if triple(q) in junctions and successor[q] in junctions}
                assert len(after)-len(new)==int(line.split()[-1]);after=new
            assert int(lines[-1].split()[-1])==len(after)
        assert read_rows(dest,n)==after
        if closure:
            from verify_twentyone_sliding_windows import read_edges
            projected=work/f'projected-graph-{cap}'; pairs=work/f'projected-pairs-{cap}'; saved=work/f'projected-marks-{cap}'
            subprocess.run([program,'--project',str(n),graph,dest,projected,pairs,saved],stdout=subprocess.DEVNULL,check=True)
            assert read_rows(saved,n)==after
            graph_rows=read_graph(projected); pair_rows=read_edges(pairs)
            assert {(m,z) for m,(s,_) in graph_rows.items() for z in range(n) if s>>z&1}=={(m,z) for m,a,b,c,z in after}
            assert {(m,a,b) for m,(_,r) in graph_rows.items() for a,v in r.items() for b in range(n) if v>>b&1}=={(m,a,b) for m,a,b,c,z in after}
            assert {(m,a,c) for m,r in pair_rows.items() for a,v in r.items() for c in range(n) if v>>c&1}=={(m,a,c) for m,a,b,c,z in after}
        print('Seven-site four named sites, budget',cap,'before and after descent',len(before),len(after),flush=True)
        previous=after
