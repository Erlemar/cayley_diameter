"""Independently project labeled boards onto three consecutive omitted sites."""
from itertools import permutations
from pathlib import Path
import struct
import subprocess

from verify_twentyone_sliding_windows import read_edges,read_graph
from verify_twentyone_window_travel import reflect
from wrapped4_single_site import turn


def read_triples(path):
    with path.open('rb') as file:
        magic,n=struct.unpack('=II',file.read(8))
        assert magic==0x57345452
        h=n//2
        states=set()
        while head:=file.read(4):
            (mask,)=struct.unpack('=I',head)
            red=[r for r in range(n) if mask>>r&1]
            blue=[r for r in range(n) if not mask>>r&1]
            values=iter(struct.unpack('='+str(h*(h+1))+'i',file.read(4*h*(h+1))))
            for a in red:
                for z in blue:
                    cs=next(values)
                    states.update((mask,a,c,z) for c in blue if cs>>c&1)
        return states


def controls(work,program):
    n,h=7,3
    sites=range(n)
    def data(p,o):
        local=tuple((p[(j+o)%n]-o)%n for j in sites)
        return sum(1<<x for x in local[:h]),local[0],local[h-1],local[h],local[-1]
    windows=[tuple(data(p,o) for o in sites) for p in permutations(sites)]
    def mirror(t):
        m,a,b,c,z=t
        f=lambda i:(h-1-i)%n
        return reflect(n,h,m),f(b),f(a),f(z),f(c)
    def triple(t):
        m,a,b,c,z=t
        return m,a,c,z
    moves=[]
    for i in sites:
        for sign in (-1,1):
            g=list(sites)
            turn(g,i,4,sign)
            moves.append(g)
    previous=None
    for cap in (2,3,4):
        src=work/f'physical-raw-{cap}'
        price=work/f'physical-marks-{cap}'
        edge_file=work/f'physical-edges-{cap}'
        result=work/f'triple-small-graph-{cap}'
        output=work/f'triple-small-states-{cap}'
        args=[program,str(n),src,price,edge_file,result,output]
        if previous:
            args.append(work/f'triple-small-states-{cap-1}')
        subprocess.run(args,check=True,stdout=subprocess.DEVNULL)
        original=read_graph(src)
        es=read_edges(edge_file)
        edges={(m,a,c) for m,v in es.items() for a,x in v.items() for c in sites if x>>c&1}
        red={(m,a,b) for m,(_,v) in original.items() for a,x in v.items() for b in sites if x>>b&1}
        steps={(m,z) for m,(s,_) in original.items() for z in sites if s>>z&1}
        def symmetrize(red,steps):
            masks={m for m,z in steps}
            rs={(m,a,b) for m,a,b in red if m in masks and reflect(n,h,m) in masks and
                (reflect(n,h,m),(h-1-b)%n,(h-1-a)%n) in red}
            masks={m for m,a,b in rs}
            return rs,{e for e in steps if e[0] in masks}
        red,steps=symmetrize(red,steps)
        states={(m,a,c,z) for m,a,c in edges for z in sites if c!=z and (m,z) in steps}
        if previous:
            def moved(g,t):
                m,a,c,z=t
                return sum(1<<g[x] for x in sites if m>>x&1),g[a],g[c],g[z]
            states={s for s in states if all(moved(g,s) in previous for g in moves)}
        marks=set()
        with price.open('rb') as f:
            assert struct.unpack('=II',f.read(8))==(0x57344d4b,n)
            while head:=f.read(4):
                (m,)=struct.unpack('=I',head)
                reds=[x for x in sites if m>>x&1]
                blues=[x for x in sites if not m>>x&1]
                for a in reds:
                    for b in reds:
                        for z in blues:
                            (options,)=struct.unpack('=H',f.read(2))
                            marks.update((m,a,b,c,z) for i,c in enumerate(blues) if options>>i&1)
        while True:
            after,before,keep_red,keep_steps=set(),set(),set(),set()
            for row in windows:
                t=row[0];m,a,b,c,z=t
                current=triple(t)
                following=triple(row[h])
                prior=triple(row[-1])[:3]
                if (current not in states or following not in states or triple(mirror(t)) not in states
                    or (m,a,b) not in red or prior not in edges or t not in marks or mirror(t) not in marks):
                    continue
                for o in (1,n-h,0,h):
                    mm,_,_,_,zz=row[o]
                    target=row[(o+h)%n][0]
                    if (mm,zz) not in steps or (reflect(n,h,target),(n-2-zz)%n) not in steps:
                        break
                else:
                    after.add(current); before.add(following); keep_red.add((m,a,b)); keep_steps.add((m,z))
            future=before&after
            keep_red,keep_steps=symmetrize(keep_red,keep_steps)
            if (future,keep_red,keep_steps)==(states,red,steps):
                break
            states,red,steps=future,keep_red,keep_steps
        assert states==read_triples(output)
        final=read_graph(result)
        assert {(m,a,b) for m,(_,v) in final.items() for a,x in v.items() for b in sites if x>>b&1}==red
        assert {(m,z) for m,(s,_) in final.items() for z in sites if s>>z&1}==steps
        previous=states
        print('Seven-site three-omission fixed point, budget',cap,'states',len(states),flush=True)
