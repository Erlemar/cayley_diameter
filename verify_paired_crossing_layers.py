"""Reproduce unrestricted 21-site crossing-score censuses and reflected-radius certificates."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import os
import subprocess
from tempfile import TemporaryDirectory

from verify_fixed_label_bound import q_value
from verify_reflection_energy import adjacent_bfs, best_lift, circular_triples
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_rotation_defects import EDGE_HASHES
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS


LEDGER=Path(__file__).with_name('twentyone_paired_crossing_radii.tsv')


def score(p):
    return q_value(p)-sum(y>i for i,y in enumerate(p))


def radius_witness():
    p=(0,9,20,19,18,17,8,7,6,5,4,3,2,1,16,15,14,13,12,11,10)
    g=score(p)+score(tuple((y+10)%21 for y in p))
    v,_=best_lift([(y+i)%21 for i,y in enumerate(p)])
    assert g==25 and 1330-circular_triples(p)+v==21*39
    assert set(p[6:14])==set(range(1,9))
    print('Paired score 25 has an attained reflected radius of 39',flush=True)


def native(exe,n,s,k,*options):
    return subprocess.check_output([exe,*map(str,(n,s,k)),*map(str,options)],text=True).splitlines()


def counts(lines):
    return {int(row[5]):int(row[7]) for line in lines if (row:=line.split())[0]=='Size'}


def radius_rows(lines):
    result={}
    for line in lines:
        g,sign,boards,orbits,r=map(int,line.split()[1::2])
        assert (g,sign) not in result
        result[g,sign]=boards,orbits,r
    return result


def small(exe):
    total=0
    for n in range(3,8):
        table=adjacent_bfs(tuple(range(n)))
        scores={p:score(p) for p in table}
        reflected={p:min(table[tuple((c-y)%n for y in p)] for c in range(n)) for p in table}
        for s in range(1,n):
            tally=Counter()
            best={}
            for p,d in table.items():
                g=scores[p]+scores[tuple((y+s)%n for y in p)]
                tally[g,d%2]+=1
                best[g,d%2]=max(reflected[p],best.get((g,d%2),-1))
                mirror=tuple((1-s-p[-i%n])%n for i in range(n))
                assert reflected[p]==reflected[mirror]
                assert g==scores[mirror]+scores[tuple((y+s)%n for y in mirror)]
                total+=1
            top=max(g for g,_ in tally)
            observed=counts(native(exe,n,s,top))
            radii=radius_rows(native(exe,n,s,top,'--radii'))
            for g in range(top+1):
                assert observed[g]==tally[g,0]+tally[g,1]
                for sign in (0,1):
                    assert radii[g,sign][::2]==(tally[g,sign],best.get((g,sign),-1))
            for k in sorted({min(top,3),min(top,6),top}):
                peak=max(v for (g,_),v in best.items() if g<=k)
                failed=native(exe,n,s,k,'--cyclic',peak-1)
                assert not any(line.startswith('All paths covered') for line in failed)
                assert native(exe,n,s,k,'--cyclic',n*n)[-1].startswith('All paths covered')
    print('Literal signed counts, adjacent radii and reflected score symmetries',total,flush=True)


def full(exe,rebuild,screen):
    expected={}
    for line in LEDGER.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        g,*values=map(int,line.split())
        assert len(values)==6 and (g,0) not in expected
        expected[g,0],expected[g,1]=tuple(values[:3]),tuple(values[3:])
    top=max(g for g,_ in expected)
    assert set(expected)=={(g,sign) for g in range(top+1) for sign in (0,1)}
    observed=counts(native(exe,21,10,max(28,screen[0] if screen else 0)))
    for g in range(top+1):
        assert expected[g,0][0]+expected[g,1][0]==observed[g]
    assert sum(observed[g] for g in range(15))==355625970
    assert [max(expected[g,s][2] for g in range(15)) for s in (0,1)]==[18,17]
    if rebuild:
        assert radius_rows(native(exe,21,10,top,'--radii'))==expected
    if screen:
        k,r=screen
        lines=native(exe,21,10,k,'--cyclic',r)
        assert lines[-1]==f'All paths covered at radius {r} score {k}'
        print(lines[-1],'fixed-pair population',sum(observed[g] for g in range(k+1)),flush=True)
    print('Exact 21-site signed radius rows',len(expected),'through paired score',top,flush=True)


def sharp_bound(tables,graphs,work,exe,selection):
    k,r=selection
    bits=counts(native(exe,21,10,k))
    env=None
    if tables:
        wrapper=work/'paired-physical.cpp'
        flags='#define WRAPPED4_RADIUS_PHYSICAL\n'
        if graphs:
            graphs=graphs.resolve()
            for cap in (37,38):
                g=graphs/f'priority-projected{cap}'
                assert (file_hash(g),file_hash(Path(str(g)+'.bin')))==GRAPH_DIGESTS[cap]
                assert file_hash(graphs/f'priority-edges{cap}')==EDGE_HASHES[cap]
            flags+='#define WRAPPED4_PAIRED_WINDOWS\n'
        wrapper.write_text(flags+'#include "verify_paired_crossing_layers.cpp"\n')
        exe,env=build_physical_search(tables,work,wrapper)
    options=['--sharp',str(r)]
    if graphs:
        controls=subprocess.check_output([exe,'--check-windows',graphs],text=True,cwd=work,env=env)
        assert 'Literal phased window comparisons 169344 permitting ' in controls
        options=['--windows',str(r),graphs]
    lines=subprocess.check_output([exe,'21','10',str(k),*options],text=True,cwd=work,env=env).splitlines()
    assert lines[-1]==f'All phases covered score {k} sign '+('even' if r==42 else 'both')
    if not tables:
        assert not any(line.startswith('Unresolved phase') for line in lines)
    print(lines[-1],'population before a sign restriction',sum(bits.values()),flush=True)
    for line in lines:
        if line.startswith('Final visits'):
            print(line,flush=True)


def peak(exe,k):
    expected={24:36,25:49}[k]
    upper=native(exe,21,10,k,'--finish',expected)
    assert upper[-1]==f'All paths covered at radius {expected} score {k}'
    lower=native(exe,21,10,k,'--finish',expected-1)
    witnesses=[s.split() for s in lower if s.startswith('Radius witness')]
    assert len(witnesses)==1
    row=witnesses[0]
    p=tuple(map(int,row[6:]))
    g=score(p)+score(tuple((y+10)%21 for y in p))
    assert sorted(p)==list(range(21)) and g==int(row[4])<=k
    v,_=best_lift([(y+i)%21 for i,y in enumerate(p)])
    assert int(row[2])==expected and 1330-circular_triples(p)+v==21*expected
    print('Exact greatest reflected radius at paired score through',k,'is',expected,flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild-radii',action='store_true')
    parser.add_argument('--screen',nargs=2,type=int,metavar=('SCORE','RADIUS'))
    parser.add_argument('--sharp',nargs=2,type=int,metavar=('SCORE','RADIUS'))
    parser.add_argument('--peak',type=int,choices=(24,25))
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--graphs',type=Path)
    a=parser.parse_args()
    if not __debug__:
        parser.error('Enable assertions to verify the results.')
    if (a.graphs and not a.tables) or (a.tables and not a.sharp) or (a.sharp and (a.sharp[0]<0 or a.sharp[1] not in (37,42))):
        parser.error('The physical tables accompany --sharp with nonnegative score and radius 37 or 42.')
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'pair'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                        Path(__file__).with_suffix('.cpp'),'-o',exe],check=True)
        small(exe)
        radius_witness()
        full(exe,a.rebuild_radii,a.screen)
        if a.sharp:
            sharp_bound(a.tables,a.graphs,Path(tmp),exe,a.sharp)
        if a.peak:
            peak(exe,a.peak)
