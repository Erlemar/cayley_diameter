"""Verify signed diameter caps near the reflections of a 21-site circle."""
from argparse import ArgumentParser
from collections import Counter, deque
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import shlex
import subprocess

from verify_twentyone_tight_rings import DATA, HERE, build, digest
from verify_tight_ring_small_deficits import physical
from wrapped4_general import minimum_lift, outgoing_counts


def affine_cycle_control():
    n=5
    cuts=[row for row in product((-1,0,1),repeat=n) if not sum(row)]
    count=0
    for p in permutations(range(n)):
        cycles=[]
        visited=set()
        for i in range(n):
            if i in visited:
                continue
            cycle=[]
            while i not in visited:
                cycle.append(i)
                visited.add(i)
                i=p[i]
            cycles.append(cycle)
        for cut in cuts:
            w=[x+n*t for x,t in zip(p,cut)]
            diff=[x-i for i,x in enumerate(w)]
            length=sum(abs((w[j]-w[i])//n) for i in range(n) for j in range(i+1,n))
            zero_cycles=sum(any(diff[j] for j in c) and sum(diff[j] for j in c)==0 for c in cycles)
            terms=[x for x in diff if x]
            size=len(terms)
            sums=[0]*(1<<size)
            blocks=[0]*(1<<size)
            for mask in range(1,1<<size):
                bit=mask&-mask
                sums[mask]=sums[mask^bit]+terms[bit.bit_length()-1]
                blocks[mask]=int(sums[mask]==0)+max(blocks[mask^(1<<j)] for j in range(size) if mask>>j&1)
            freq=Counter(terms)
            pairs=sum(min(v,freq[-x]) for x,v in freq.items() if x>0)
            pos=sum(x>0 for x in terms)
            coarse=min(pos,size-pos,(size+pairs)//3)
            assert length<=sum(map(abs,terms))-size+zero_cycles
            assert zero_cycles<=blocks[-1]<=coarse
            count+=1
    assert count==6120
    rotation=(2,3,4,5,6,0,1)
    delta=[v-i for i,v in enumerate(rotation)]
    assert sum(delta)==0 and not any(sum(group)==0 for k in range(1,7) for group in combinations(delta,k))
    print('Affine cycle bound on',count,'five-site lifts and a strict seven-site example.',flush=True)


def boundary_examples():
    cases=[
        ([10,11,12,13,9,8,6,17,18,4,3,2,1,0,20,19,5,7,16,15,14],45,39,103,
         [-1,-14,-15,-18,13,17,-3,-5,-18,-2,-7,10,8,-6,-5,8,-6,-9,-3,-19,-5,
          16,15,-18,8,4,-11,-14,7,15,5,20,-8,19,-18]),
        ([0,11,12,13,18,17,16,15,14,19,20,1,10,9,8,7,6,5,4,3,2],49,44,102,
         [-13,-7,-9,-10,4,13,3,-14,-6,11,-7,-10,-18,-7,-20,-1,21,-17,-18,-20,
          14,-1,-2,11,14,-10,-19,3,12,11,-20,-9,-2,10]),
    ]
    for p,footrule,radius,adjacent,word in cases:
        relative=[[(b-x)%21 for x in p] for b in range(21)]
        assert min(sum(min((x-i)%21,(i-x)%21) for i,x in enumerate(v)) for v in relative)==footrule
        assert min(sum(outgoing_counts(minimum_lift(v))) for v in relative)==radius
        assert sum(outgoing_counts(minimum_lift(p)))==adjacent
        physical(p,word)
        lower=(adjacent+2)//3
        assert len(word)==lower+(adjacent-lower)%2
        print('Reflected travel',footrule,'nearest adjacent radius',radius,
              'exact physical distance',len(word),flush=True)


def rotation_quotient(n):
    identity=tuple(range(n))
    queue=deque([identity])
    distance={identity:0}
    while queue:
        p=queue.popleft()
        for i in range(n):
            j=(i+1)%n
            q=list(p)
            q[i],q[j]=q[j],q[i]
            first=q[0]
            state=tuple((v-first)%n for v in q)
            if state not in distance:
                distance[state]=distance[p]+1
                queue.append(state)
    assert len(distance)==factorial(n-1)
    return distance


def axis_gaps(binary,n,radius):
    output=subprocess.check_output([binary,str(n),str(radius)],text=True).splitlines()
    title,number=output[0].split()
    assert title=='Histograms'
    rows=[]
    for expected,line in enumerate(output[1:],2):
        tag,*fields=line.split()
        values=list(map(int,fields))
        assert tag=='Gap' and len(values)==4 and values[0]==expected
        rows.append(values)
    assert len(rows)==max(0,2*radius//n-1)
    return int(number),rows


def axis_count(binary,n,radius,group):
    fields=subprocess.check_output([binary,str(n),str(radius),group],text=True).split()
    assert fields[:4]==['Circle',str(n),str(radius),group] and len(fields)==6
    return list(map(int,fields[4:]))


def union_counts(n,single,adjacent,gaps):
    return [n*(single[p]-adjacent[p]-sum(row[2+p] for row in gaps)) for p in (0,1)]


def small(n,work,counter,gap_counter):
    binary=work/f'reflected-{n}'
    subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-O3','-std=c++17',
                    f'-DREFLECTED_TRAVEL_SIZE={n}',HERE/'verify_twentyone_reflected_travel.cpp',
                    '-o',binary],check=True)
    limits=(n-1,n-2)
    leaves=work/'small-boards'
    rows=subprocess.check_output([binary,'0',str(n*(n//2)),*map(str,limits),leaves],text=True)
    expected=Counter()
    anchored=set()
    radius_limit={5:4,7:8,9:13}[n]
    max_gap=2*radius_limit//n
    distances=[[min((x-j)%n,(j-x)%n) for x in range(n)] for j in range(n)]
    singles=[0,0]
    union=[0,0]
    forward=[[0,0] for _ in range(max_gap+1)]
    for relative,radius in rotation_quotient(n).items():
        sign=radius%2
        delta=[(x-i)%n for i,x in enumerate(relative)]
        axes={j for j,dist in enumerate(distances) if sum(dist[x] for x in delta)<=radius_limit}
        if axes:
            union[sign]+=n
            singles[sign]+=len(axes)
            for j in axes:
                for step in range(1,max_gap+1):
                    if (j+step)%n in axes:
                        forward[step][sign]+=1
                        break
        if radius<limits[sign]:
            continue
        for offset in range(n):
            p=tuple((x+offset)%n for x in relative)
            displacement=[(x-i+n//2)%n-n//2 for i,x in enumerate(p)]
            if sum(displacement)<0:
                continue
            length=sum(map(abs,displacement))
            expected[length,sign]+=1
            nonzero=Counter(x%n for x in displacement if x)
            first=min(nonzero,key=lambda k:(nonzero[k],k))
            if p[0]==first:
                anchored.add((length,*((-x)%n for x in p)))
    for row in rows.splitlines():
        L,_,_,_,_,even,odd,*_=map(int,row.split())
        assert (even,odd)==(expected.pop((L,0),0),expected.pop((L,1),0))
    assert not expected
    actual=[tuple(map(int,line.split())) for line in leaves.read_text().splitlines()]
    assert len(actual)==len(anchored) and set(actual)==anchored
    assert singles==axis_count(counter,n,radius_limit,'0')
    assert forward[1]==axis_count(counter,n,radius_limit,'01')
    _,gaps=axis_gaps(gap_counter,n,radius_limit)
    assert all(row[2:]==forward[row[0]] for row in gaps)
    assert union_counts(n,singles,forward[1],gaps)==union
    print('All',factorial(n),'labeled boards at',n,'sites agree with the adjacent-swap BFS.',flush=True)


def screen(case,boards,work,graphs,executable):
    for cap in case['screens']:
        terms=work/('terms-'+cap)
        rows=subprocess.check_output([executable,cap,graphs,boards,terms,'--all-populations'],text=True)
        totals=[0]*5
        for j,line in enumerate(rows.splitlines(),1):
            a,b,*counts=map(int,line.split())
            assert (a,b)==(int(cap),j) and len(counts)==5
            totals=[u+v for u,v in zip(totals,counts)]
        assert j==20 and totals==case['screens'][cap]
        assert sum(totals)==21*sum(row[7+(int(cap)%2)] for row in case['rows'])
        assert not totals[-1] and not terms.stat().st_size
        print('Signed bound',cap,'phase classifications',*totals,flush=True)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--graphs',type=Path,help='replay all physical phase tests using the signed graph files')
    ap.add_argument('--enumerate',action='store_true',help='also reconstruct every 21-site radius and leaf')
    ap.add_argument('--population',action='store_true',help='recount the unions over all 21 reflection axes')
    ap.add_argument('--footrule',type=int,help='select a boundary travel for verification')
    ap.add_argument('--zero-blocks',action='store_true',help='use the alternate exact zero-sum filter where its row is available')
    args=ap.parse_args()
    receipt=json.loads((HERE/'twentyone_reflected_travel_receipt.json').read_text())
    cases=[case for case in receipt['cases'] if args.footrule is None
           or case['arguments'][0]<=args.footrule<=case['arguments'][1]]
    if not cases:
        ap.error('The selected travel is outside the certified cases.')
    affine_cycle_control()
    boundary_examples()
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        counter=build('verify_relative_circular_travel_counts',work)
        gap_counter=build('verify_circular_travel_axis_gaps',work)
        for n in (5,7,9):
            small(n,work,counter,gap_counter)
        for r,counts in receipt['balls'].items():
            radius=int(r)
            if args.footrule is not None and args.footrule!=radius:
                continue
            assert axis_count(counter,21,radius,'0')==counts
            data=receipt['populations'][r]
            assert union_counts(21,counts,data['adjacent'],data['gaps'])==data['union']
            if args.population:
                assert axis_count(counter,21,radius,'01')==data['adjacent']
                assert axis_gaps(gap_counter,21,radius)==(data['histograms'],data['gaps'])
            print('Union over reflection axes at travel',r,'even and odd',*data['union'],flush=True)
        if args.graphs or args.enumerate:
            native=build('verify_twentyone_reflected_travel',work)
            if args.graphs:
                graphs=args.graphs.resolve()
                for name,sha in DATA.items():
                    assert digest(graphs/name)==sha
                tester=build('verify_twentyone_tight_destinations',work)
            for case in cases:
                boards=work/'phase-boards'
                alternate=args.zero_blocks and 'zero_block_rows' in case
                flags=['--zero-blocks'] if alternate else []
                expected=case['zero_block_rows'] if alternate else case['rows']
                output=subprocess.check_output([native,*map(str,case['arguments']),boards,*flags],text=True)
                assert [list(map(int,z.split())) for z in output.splitlines()]==expected
                assert digest(boards)==case['board_sha256']
                if args.graphs:
                    screen(case,boards,work,graphs,tester)
        print('Reflected circular travel and signed fixed-axis counts verified.',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
