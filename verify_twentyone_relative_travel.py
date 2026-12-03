"""Certify small circular travel from a rotation on the 21-site wrapped-four graph."""
from argparse import ArgumentParser
from collections import Counter
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import re
import shlex
import subprocess

from verify_twentyone_tight_rings import DATA, HERE, build, digest
from verify_relative_travel_ball_counts import line_ball, overlap, signed_ball, signed_overlap
from verify_twentyone_surplus_histograms import minimum_surplus
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_single_site import turn


def boundary_example():
    p=[13,10,11,12,15,14,16,19,9,1,17,20,0,18,2,3,4,5,7,6,8]
    turns=(-11,6,-15,-12,-7,4,-9,-16,-13,7,-18,-10,3,-15,-12,9,6,
           -19,1,-19,-16,-17,-13,-14,-20,-17,10,9,4,-21,-2,-18,16,-20,-2)
    costs=[sum(min((x-i-t)%21,(i+t-x)%21) for i,x in enumerate(p)) for t in range(21)]
    histogram=Counter((x-i)%21 for i,x in enumerate(p))
    assert min(costs)==costs[9]==30 and sum(outgoing_counts(minimum_lift(p)))==99
    assert minimum_surplus(tuple(histogram[j] for j in range(21)))==15
    for move in turns:
        turn(p,abs(move)-1,4,1 if move>0 else -1)
    assert p==list(range(21)) and len(turns)==35
    print('Replayed 35 turns on a boundary board of adjacent distance 99 and strict surplus 15.',flush=True)


def small_controls(work):
    for n in (5,7,9):
        winding=Counter()
        sizes=Counter()
        for v in permutations(range(n)):
            delta=[(x-i+n//2)%n-n//2 for i,x in enumerate(v)]
            if sum(delta)==n:
                winding[sum(-x for x in delta if x<0)]+=1
            area=sum(max(0,x-i) for i,x in enumerate(v))
            if area<=5:
                size=next(j for j in range(1,n+1) if max(v[:j])==j-1)
                sizes[area,size]+=1
        for name in ('relative_travel','low_winding'):
            exe=work/(name+str(n))
            subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-O3','-std=c++17',
                            f'-DRELATIVE_TRAVEL_CIRCLE_SIZE={n}',HERE/f'verify_twentyone_{name}.cpp',
                            '-o',exe],check=True)
            if name=='low_winding':
                for t in range(5):
                    row=subprocess.check_output([exe,str(t),'15',os.devnull],text=True).split()
                    assert row[-2]=='labeled' and int(row[-1])==winding[t]
            else:
                lines=subprocess.check_output([exe,'0','5',os.devnull],text=True).splitlines()
                for line in lines:
                    tag,a,label,size,*cells=line.split()
                    assert tag=='Area' and label=='length'
                    assert sum(map(int,cells))==sizes.pop((int(a),int(size)),0)
                assert not sizes
        print('All',n,'site boards checked against the matched-cut and winding enumerators.',flush=True)


def circular_census(work):
    exe=build('verify_relative_circular_travel_counts',work)
    centers=('0','01','02','012')
    for n,radius in ((5,3),(7,7),(9,10),(21,30)):
        rows=[]
        for group in centers:
            out=subprocess.check_output([exe,str(n),str(radius),group],text=True).split()
            assert out[:4]==['Circle',str(n),str(radius),group]
            rows.append(tuple(map(int,out[4:])))
        if n==21:
            assert rows==[(37308342674,37308429884),(2808462112,2808493120),
                          (150761857,151338771),(150761857,151338771)]
        else:
            exact=[[0,0] for _ in centers]
            union=[0,0]
            for v in permutations(range(n)):
                sign=sum(x>y for i,x in enumerate(v) for y in v[i+1:])%2
                costs=[sum(min((x-i-t)%n,(i+t-x)%n) for i,x in enumerate(v))
                       for t in range(n)]
                for j,group in enumerate(centers):
                    exact[j][sign]+=all(costs[int(t)]<=radius for t in group)
                union[sign]+=min(costs)<=radius
            assert rows==list(map(tuple,exact))
            assert union==[n*(a-b-c+d) for a,b,c,d in zip(*rows)]
    result=tuple(21*(a-b-c+d) for a,b,c,d in zip(*rows))
    assert result==(724497491802,724498672044)
    print('All rotations at circular travel through 30, exact even and odd counts',*result,flush=True)


def area_counts(length,maximum):
    states={(0,0):1}
    for i in range(21):
        new=Counter()
        for (height,area),number in states.items():
            for h,ways in ((height+1,1),(height,2*height+1),(height-1,height**2)):
                if h<0 or area+h>maximum or (i<length-1 and not h) or (i in (length-1,20) and h):
                    continue
                if ways:
                    new[h,area+h]+=number*ways
        states=new
    return {a:z for (h,a),z in states.items() if h==0}


def authenticate(graphs,tables):
    for name,expected in DATA.items():
        assert digest(graphs/name)==expected
    packets=re.findall(r'^([0-9a-f]{64}) +(w4_packet_radius_[0-6]\.bin)$',
                       (HERE/'twenty_certificate.txt').read_text(),re.M)
    assert len(packets)==7
    for checksum,name in packets:
        assert digest(tables/name)==checksum


def budgets(work,boards,name,screen,pricer,graphs,tables,receipt):
    for cap in (37,38):
        terms=work/f'{name}-{cap}-terms'
        result=subprocess.check_output([screen,str(cap),graphs,boards,terms,'--all-populations'],text=True)
        rows=[list(map(int,row.split())) for row in result.splitlines()]
        assert len(rows)==20
        costs=[0]*5
        for j,(score,group,*columns) in enumerate(rows,1):
            assert (score,group)==(cap,j) and len(columns)==5
            costs=[x+y for x,y in zip(costs,columns)]
        expected=receipt[name][str(cap)]
        assert costs==expected['screen']
        if costs[-1]:
            with terms.open() as inp:
                audit=subprocess.check_output([pricer,HERE/'shortened_grid_profiles.txt',tables,str(cap),
                                               '--phase-column'],stdin=inp,text=True)
            paid={}
            for line in audit.splitlines():
                assert not line.startswith('Open ')
                if line.startswith('Root '):
                    _,root,*columns=line.split()
                    vector=list(map(int,columns))
                    assert len(vector)==6 and vector[1]==sum(vector) and root not in paid
                    paid[root]=vector[1]
            assert paid==expected['paid'] and sum(paid.values())==costs[-1]
        else:
            assert terms.stat().st_size==0 and not expected['paid']
        print(name,'budget',cap,'phase classifications',*costs,flush=True)


def full(work,graphs,tables,receipt):
    authenticate(graphs,tables)
    screen=build('verify_twentyone_tight_destinations',work)
    pricer=build('verify_twentyone_walk_terminals',work)
    area=build('verify_twentyone_relative_travel',work)
    winding=build('verify_twentyone_low_winding',work)
    boards=work/'boards'
    generated=subprocess.check_output([area,'13','15',boards],text=True).splitlines()
    assert generated==receipt['area_rows']
    budgets(work,boards,'area',screen,pricer,graphs,tables,receipt)
    for t in (3,4):
        generated=subprocess.check_output([winding,str(t),'15',boards],text=True).strip()
        assert generated==receipt[f'winding{t}_row']
        budgets(work,boards,f'winding{t}',screen,pricer,graphs,tables,receipt)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    args=parser.parse_args()
    if bool(args.graphs)!=bool(args.tables):
        parser.error('Supply both graph and packet-table directories.')
    boundary_example()
    receipt=json.loads((HERE/'twentyone_relative_travel_receipt.json').read_text())
    screens=[receipt[group][str(cap)]['screen'] for group in ('area','winding3','winding4') for cap in (37,38)]
    assert sum(map(sum,screens))==89245296 and sum(row[-1] for row in screens)==4966507
    for line in receipt['area_rows']:
        tag,a,label,length,*counts=line.split()
        assert tag=='Area' and label=='length'
        assert sum(map(int,counts))==area_counts(int(length),15).get(int(a),0)
    ball,intersection=line_ball(21,15),overlap(21,15)
    union=21*(ball-intersection)
    difference=21*(signed_ball(21,15)-signed_overlap(21,15))
    assert (ball,intersection,union,(union+difference)//2,(union-difference)//2)==(
        25042827460,7187270,525748443990,262874182620,262874261370)
    print('Fixed cut and all target phases, exact signed counts',
          (union+difference)//2,(union-difference)//2,flush=True)
    with TemporaryDirectory() as d:
        work=Path(d)
        small_controls(work)
        circular_census(work)
        if args.graphs:
            full(work,args.graphs.resolve(),args.tables.resolve(),receipt)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
