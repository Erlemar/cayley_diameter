"""Count the unresolved signed travel bands using disjoint and adjoining physical windows."""

import argparse
from hashlib import sha256
from functools import lru_cache
from collections import deque
from itertools import combinations, permutations
from math import factorial
import os
from pathlib import Path
from random import Random
import struct
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_adjacent_layers import BASE_ARCHIVE, PROJECT, SOURCE_ARCHIVE, build
from verify_twentyone_odd_frontier import ARCHIVES, NINE, extract_hall
from wrapped4_single_site import turn


def reflect(n,h,m):
    return sum(1<<((h-1-i)%n) for i in range(n) if m>>i&1)


def build_marked_prices(work,table_directory):
    prices=work/'four-mark'
    hashes=dict((name,digest) for digest,name in (row.split() for row in
                (work/'PHYSICAL-SHA256SUMS.txt').read_text().splitlines()))
    for name in ('w4marked10ends.txt','w4marked11ends.txt'):
        path=(table_directory/name).resolve()
        assert sha256(path.read_bytes()).hexdigest()==hashes[name]
        (work/name).symlink_to(path)
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-I'+str(work),
                    str(PROJECT/'verify_twentyone_marked_window_prices.cpp'),'-o',str(prices)],check=True)
    return prices


def write_marks(prices,cap,target,work,alternatives=2):
    marks=work/(f'marks-{cap}.bin' if alternatives==2 else f'marks-{alternatives}-{cap}.bin')
    output=subprocess.check_output([str(prices),str(cap),str(target),str(marks),str(alternatives)],cwd=work,text=True)
    print(output.rstrip(),flush=True)
    expected={(2,37):(154404,1360925085,26290), (2,38):(66948,607847075,11440),
              (8,36):(260978,2190761006,44440), (8,37):(154404,1327619671,26290),
              (8,38):(66948,595007677,11440)}[alternatives,cap]
    assert tuple(int(output.split()[k]) for k in (2,6,9))==expected
    return marks


def graph_controls(work,program):
    rng = Random(686)
    for n in (7,9):
        h = n//2
        masks = [sum(1<<x for x in a) for a in combinations(range(n),h)]
        ids = {m:i for i,m in enumerate(masks)}
        rows = {}
        lines = []
        for m in masks:
            mirror = ids[reflect(n,h,m)]
            steps = sum(1<<j for j in range(n) if not m>>j&1 and rng.randrange(7))
            ends = {a:sum(1<<b for b in range(n) if m>>b&1 and a!=b and rng.randrange(6))
                    for a in range(n) if m>>a&1}
            rows[m] = steps, ends, steps.bit_count()*sum(v.bit_count() for v in ends.values())
            lines.append(' '.join(map(str,(m,mirror,steps,*ends.values()))))
        path = work/f'control{n}'
        path.write_text('\n'.join(lines)+'\n')
        marks = {}
        mark_rng=Random(68600+n)
        marks_path=work/f'marks{n}'
        with marks_path.open('wb') as stream:
            stream.write(struct.pack('=II',0x57344d4b,n))
            for m in masks:
                if not rows[m][0]:
                    continue
                red=[s for s in range(n) if m>>s&1]
                blue=[s for s in range(n) if not m>>s&1]
                stream.write(struct.pack('=I',m))
                for a in red:
                    for b in red:
                        for z in blue:
                            allowed={c for c in blue if c!=z and a!=b and mark_rng.randrange(6)}
                            marks[m,a,b,z]=allowed
                            stream.write(struct.pack('=H',sum(1<<k for k,c in enumerate(blue) if c in allowed)))
        threshold = h*h
        def passes(coords):
            m = sum(1<<i for i in coords)
            steps,ends,score = rows[m]
            return (steps and score>=threshold and ends[coords[0]]>>coords[-1]&1)
        @lru_cache(None)
        def partial(origin,sites,first=-1,last=-1,omitted=-1):
            sites = tuple((x-origin)%n for x in sites)
            m = sum(1<<x for x in sites)
            if omitted>=0 and not rows[m][0]>>((omitted-origin)%n)&1:
                return False
            for a,b in permutations(sites,2):
                if first>=0 and (a+origin)%n!=first or last>=0 and (b+origin)%n!=last:
                    continue
                coords = (a,*(x for x in sites if x not in (a,b)),b)
                if passes(coords) and passes(tuple((h-1-x)%n for x in reversed(coords))):
                    return True
            return False

        @lru_cache(None)
        def marked_extension(origin,sites,first,last,following,omitted):
            normalized=tuple((s-origin)%n for s in sites)
            m=sum(1<<s for s in normalized)
            for a,b in permutations(sites,2):
                if first>=0 and a!=first or last>=0 and b!=last:
                    continue
                if not partial(origin,sites,a,b):
                    continue
                for z in range(n):
                    if omitted>=0 and z!=omitted or not rows[m][0]>>((z-origin)%n)&1:
                        continue
                    choices=marks[m,(a-origin)%n,(b-origin)%n,(z-origin)%n]
                    if choices and (following<0 or (following-origin)%n in choices):
                        return True
            return False

        @lru_cache(None)
        def supported(first,z):
            other = tuple(sorted(set(range(n))-set(first)-{z}))
            left,right,exact,physical=set(),set(),set(),set()
            for a,b in permutations(first,2):
                if not partial(0,first,a,b,z):
                    continue
                for c,d in permutations(other,2):
                    if not partial(h,other,c,d,b):
                        continue
                    near = ((n-1,first,b,z,z,-1,d), (1,first,a,c,-1,c,a),
                            (h-1,other,d,b,b,-1,-1), (h+1,other,c,z,-1,z,c))
                    if all(partial(o,tuple(sorted((set(panel)-{drop})|{add})),f,l,omit)
                           for o,panel,drop,add,f,l,omit in near):
                        left.add((a,b))
                        right.add((c,d))
                        exact.add((a,b,c,d))
                        one=sum(1<<s for s in first)
                        two=sum(1<<((s-h)%n) for s in other)
                        interiors=(b,-1,d,a)
                        if (c in marks[one,a,b,z] and
                            (z-h)%n in marks[two,(c-h)%n,(d-h)%n,(b-h)%n] and
                            all(marked_extension(o,tuple(sorted((set(panel)-{drop})|{add})),
                                                 f,l,following,omit)
                                for (o,panel,drop,add,f,l,omit),following in zip(near,interiors))):
                            physical.add((a,b,c,d))
            return left,right,exact,physical

        totals = [0,0]
        adjoining = [0,0]
        joint,marked=[0,0],[0,0]
        low,high = h*h-3,h*h+3
        for p in permutations(range(n)):
            travel = sum(min(abs(i-v),n-abs(i-v)) for i,v in enumerate(p))
            if not low<=travel<=high:
                continue
            if not rows[sum(1<<i for i in p[:h])][0]>>p[-1]&1:
                continue
            panels = (p[:h],tuple((v-h)%n for v in p[h:-1]))
            if not all(passes(a) and passes(tuple((h-1-v)%n for v in reversed(a))) for a in panels):
                continue
            sign = sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
            totals[sign]+=1
            left,right,exact,physical = supported(tuple(sorted(p[:h])),p[-1])
            adjoining[sign] += (p[0],p[h-1]) in left and (p[h],p[-2]) in right
            key=(p[0],p[h-1],p[h],p[-2])
            joint[sign] += key in exact
            marked[sign] += key in physical
        for sign in (0,1):
            result = subprocess.check_output([str(program),str(n),str(path),str(sign),str(low),
                                              str(high),str(threshold)],text=True)
            assert int(result)==totals[sign]
            result = subprocess.check_output([str(program),str(n),str(path),str(sign),str(low),
                                              str(high),str(threshold),'--adjoining'],text=True)
            assert int(result)==adjoining[sign]
            command=[str(program),str(n),str(path),str(sign),str(low),str(high),str(threshold),'--joint']
            assert int(subprocess.check_output(command,text=True))==joint[sign]
            assert int(subprocess.check_output([*command,str(marks_path)],text=True))==marked[sign]
        print('Literal signed control, sites',n,'two windows',*totals,
              'projected adjoining windows',*adjoining,'joint',*joint,'four-mark',*marked,flush=True)


def physical_descent_control(work,program):
    """Every actually distant board on seven sites must survive each refinement."""
    n,h=7,3
    identity=tuple(range(n))
    distance={identity:0}
    queue=deque([identity])
    while queue:
        board=queue.popleft()
        for start in range(n):
            for direction in (-1,1):
                neighbor=list(board)
                turn(neighbor,start,4,direction)
                neighbor=tuple(neighbor)
                if neighbor not in distance:
                    distance[neighbor]=distance[board]+1
                    queue.append(neighbor)
    assert len(distance)==factorial(n)
    masks=sorted(sum(1<<x for x in v) for v in combinations(range(n),h))
    lookup={m:i for i,m in enumerate(masks)}
    previous=None
    for cap in (2,3,4):
        distant=[p for p,d in distance.items() if d>cap and (d-cap)%2==0]
        rows={m:[0,[0]*n] for m in masks}
        for p in distant:
            m=sum(1<<x for x in p[:h])
            rows[m][0]|=1<<p[-1]
            rows[m][1][p[0]]|=1<<p[h-1]
        original,refined=work/f'raw-small-{cap}',work/f'fixed-small-{cap}'
        with original.open('w') as out:
            for m,(steps,ends) in rows.items():
                print(m,lookup[reflect(n,h,m)],steps,*(ends[a] for a in range(n) if m>>a&1),file=out)
        subprocess.run([str(program),str(n),str(original),'0',str(refined),'fixed',
                        *([str(previous)] if previous else [])],stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL,check=True)
        actual={}
        for line in refined.read_text().splitlines():
            m,_,steps,*remaining=map(int,line.split())
            actual[m]=steps,dict(zip((a for a in range(n) if m>>a&1),remaining))
        for p in distant:
            m=sum(1<<x for x in p[:h])
            steps,ends=actual[m]
            assert steps>>p[-1]&1 and ends[p[0]]>>p[h-1]&1
        assert distant
        print('Literal physical descent, seven sites, budget',cap,'distant boards',len(distant),flush=True)
        previous=refined


def check(work,refine=False,table_directory=None):
    for name in (BASE_ARCHIVE,SOURCE_ARCHIVE,NINE):
        assert sha256((PROJECT/name).read_bytes()).hexdigest()==ARCHIVES[name]
    extract_hall(work)
    generator,program = work/'graphs', work/'window-travel'
    if refine:
        source=work/'signed-root-counts.cpp'
        contents=source.read_text()
        assert contents.count('cap<37||cap>39')==1
        source.write_text(contents.replace('cap<37||cap>39','cap<36||cap>39'))
    build(work/'signed-root-counts.cpp',generator)
    build(Path(__file__).with_suffix('.cpp'),program)
    graph_controls(work,program)
    surviving = []
    for cap,lower,upper,score,expected,projected in (
            (37,124,183,120,3062638559890343128,2732821528997824794),
            (38,135,179,108,590495098759809289,480735040947989062)):
        graph = work/f'graph{cap}'
        subprocess.run([str(generator),str(work),str(cap),str(graph),str(work/'roots')],check=True)
        value = int(subprocess.check_output([str(program),'21',str(graph),str(cap%2),str(lower),
                                              str(upper),str(score)],text=True))
        assert value == expected
        print('Budget',cap,'boards passing both windows in the middle travel band',value,flush=True)
        value = int(subprocess.check_output([str(program),'21',str(graph),str(cap%2),str(lower),
                                              str(upper),str(score),'--adjoining'],text=True))
        assert value==projected
        surviving.append(value)
        print('Budget',cap,'boards after adjoining-window projections',value,flush=True)
    covered = factorial(21)-sum(surviving)
    print('Signed caps certified on at least',covered,'of',factorial(21),'boards',flush=True)
    if not refine:
        return
    descent=work/'window-descent'
    build(PROJECT/'verify_twentyone_window_descent.cpp',descent)
    physical_descent_control(work,descent)
    if table_directory:
        prices=build_marked_prices(work,table_directory)
    subprocess.run([str(generator),str(work),'36',str(work/'graph36'),str(work/'roots')],check=True)
    previous=None
    refined_counts=[]
    for cap,threshold,counts in ((36,0,(260978,2605761,21049021)),
                                 (37,120,(154404,1376651,11919013)),
                                 (38,108,(66948,515705,4889138))):
        target=work/f'fixed{cap}'
        result=subprocess.run([str(descent),'21',str(work/f'graph{cap}'),str(threshold),str(target),
                               'fixed',*([str(previous)] if previous else [])],check=True,
                              capture_output=True,text=True)
        print(result.stderr.rstrip(),flush=True)
        lines=result.stderr.splitlines()
        assert len(lines)==2 and tuple(int(lines[-1].split()[k]) for k in (4,6,9))==counts
        previous=target
        if cap==36:
            continue
        low,high=(124,183) if cap==37 else (135,179)
        command=[str(program),'21',str(target),str(cap%2),str(low),str(high),'0','--joint']
        value=int(subprocess.check_output(command,text=True))
        assert value=={37:2391944392563677441,38:380148724231556790}[cap]
        print('Budget',cap,'joint endpoint and travel count',value,flush=True)
        if table_directory:
            marks=write_marks(prices,cap,target,work)
            value=int(subprocess.check_output([*command,str(marks)],text=True))
            assert value=={37:2367951716193026293,38:378849881149403045}[cap]
            print('Budget',cap,'joint count with physical four-mark prices',value,flush=True)
        refined_counts.append(value)
    print('Joint signed caps certified on at least',factorial(21)-sum(refined_counts),
          'of',factorial(21),'boards',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refine',action='store_true',help='rebuild neighboring-budget and joint endpoint tests')
    parser.add_argument('--marked',type=Path,metavar='TABLE_DIRECTORY',
                        help='also use the two authenticated marked physical price tables')
    args=parser.parse_args()
    with TemporaryDirectory() as directory:
        check(Path(directory),args.refine or bool(args.marked),args.marked)
