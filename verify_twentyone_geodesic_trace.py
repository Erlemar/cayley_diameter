"""Count fully labeled boards passing the signed omission tests at all 21 rank origins."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from functools import lru_cache
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
from random import Random
import subprocess
import struct
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from verify_twentyone_adjacent_layers import BASE_ARCHIVE, PROJECT, SOURCE_ARCHIVE, build
from verify_twentyone_odd_frontier import (ARCHIVES, EXTENSION, EXTENSION_SHA, NINE, PREVIOUS,
    PUBLISHED, PUBLISHED_SHA, SCORE_EXTENSIONS, SCORES, SHARP, extract_hall)
from verify_twentyone_window_travel import build_marked_prices, reflect, write_marks
from wrapped4_general import minimum_lift, outgoing_counts
from wrapped4_single_site import turn


def remaining(graph,cap):
    """Canonical frontier at (679), before the trace-selected Hall searches."""
    previous=set()
    for name,member in ((SHARP,f'sharp-{cap}.tsv'),(PREVIOUS,f'nine-{cap}.tsv')):
        assert sha256((PROJECT/name).read_bytes()).hexdigest()==ARCHIVES[name]
        with ZipFile(PROJECT/name) as z:
            keys={int(line.split()[0]) for line in z.read(member).splitlines()}
        assert previous.isdisjoint(keys)
        previous.update(keys)
    files=[(PUBLISHED,PUBLISHED_SHA),(EXTENSION,EXTENSION_SHA)] if cap==37 else []
    for path,digest in [*files,SCORES[cap][:2],SCORE_EXTENSIONS[cap][:2]]:
        assert sha256(path.read_bytes()).hexdigest()==digest
        keys={int(line.split()[0]) for line in path.read_text().splitlines()}
        assert previous.isdisjoint(keys)
        previous.update(keys)
    roots=[]
    for i,line in enumerate(graph.read_text().splitlines()):
        m,mirror,steps=map(int,line.split()[:3])
        if i<=mirror and steps:
            roots.append(m)
    assert previous<=set(roots)
    roots=[m for m in roots if m not in previous]
    assert len(roots)==(51071 if cap==37 else 25166)
    return roots


def inverse_middle_control(n,masks,links,ends,joint=None):
    h,k=n//2,n//4
    groups=[tuple(range(t*k+(t==3),(t+1)*k+(t==3))) for t in range(4)]+[(3*k,)]
    which={r:t for t,group in enumerate(groups) for r in group}
    arcs=[{(o+j)%n for j in range(h)} for o in range(n)]
    support={}
    priority={m:i for i,m in enumerate(masks)}
    def shifted(m,o):
        return sum(1<<((r-o)%n) for r in range(n) if m>>r&1)
    all_sites=(1<<n)-1
    def edge(m,z):
        if not links[m]>>z&1:
            return False
        v=shifted(all_sites^m^(1<<z),h)
        return bool(links[v] and links[reflect(n,h,m)] and links[reflect(n,h,v)]>>((-2-z)%n)&1)
    for m in masks:
        reds=[r for r in range(n) if m>>r&1]
        blues=[r for r in range(n) if not m>>r&1]
        fronts=[c for c in blues if edge(shifted(all_sites^m^(1<<c),-h),(c+h)%n)]
        backs=[z for z in blues if edge(m,z)]
        for o in range(n):
            red_ranks={(r+o)%n for r in reds}
            counts=tuple(len(set(g)&red_ranks) for g in groups)
            red_pairs=[(a,b) for a,b in permutations(reds,2) if ends[m,a]>>b&1]
            blue_pairs=[(c,z) for c in fronts for z in backs if c!=z]
            classes={tuple(which[(x+o)%n] for x in (a,b,c,z))
                     for a,b in red_pairs for c,z in blue_pairs if joint is None or joint(m,a,b,c,z)}
            for cls in classes:
                key=(o,counts,*cls)
                support[key]=max(support.get(key,-1),min(priority[m],priority[reflect(n,h,m)]))
    low,high=(4,7) if n==5 else (17,23)
    @lru_cache(None)
    def travel(t,sites):
        costs=[sum(min(abs(r-x),n-abs(r-x)) for r,x in zip(groups[t],order)) for order in permutations(sites)]
        return min(costs),max(costs)
    def passes(p,required=0):
        cells=[{p[r] for r in g} for g in groups]
        ranges=[travel(t,tuple(sorted(cell))) for t,cell in enumerate(cells)]
        if sum(v[0] for v in ranges)>high or sum(v[1] for v in ranges)<low:
            return False
        owner={x:t for t,cell in enumerate(cells) for x in cell}
        return all(support.get((o,tuple(len(arc&cell) for cell in cells),owner[o],owner[(o+h-1)%n],
                    owner[(o+h)%n],owner[(o-1)%n]),-1)>=required for o,arc in enumerate(arcs))
    return low,high,passes


def prescribed_counts(program,graph,n,width,offset):
    words=subprocess.check_output([str(program),str(graph),str(width),str(offset),str(n)],text=True).split()
    assert words[:5]==['Fixed',str(width),'offset',str(offset),'live'] and words[5]=='masks'
    assert words[7]=='even' and words[9]=='odd' and len(words)==11
    return int(words[6]),int(words[8]),int(words[10])


def literal_marks(n,masks,links,ends,path,with_relation=False,keep_denominator=7):
    h=n//2
    rng=Random(693)
    table={}
    with path.open('wb') as f:
        f.write(struct.pack('=II',0x57344d4b,n))
        for m in masks:
            if not links[m]: continue
            red=[i for i in range(n) if m>>i&1]
            blue=[i for i in range(n) if not m>>i&1]
            f.write(struct.pack('=I',m))
            for a in red:
                for b in red:
                    for z in blue:
                        row=[c for c in blue if c!=z and a!=b and rng.randrange(keep_denominator)]
                        table[m,a,b,z]=set(row)
                        f.write(struct.pack('=H',sum(1<<i for i,x in enumerate(blue) if x in row)))
    def relation(m,a,b,c,z):
        mirror=lambda x:(h-1-x)%n
        reflected=reflect(n,h,m)
        return (ends[m,a]>>b&1 and c in table.get((m,a,b,z),()) and
                ends[reflected,mirror(b)]>>mirror(a)&1 and mirror(z) in table.get((reflected,mirror(b),mirror(a),mirror(c)),()))
    def permits(board,origin):
        p=[(board[(origin+i)%n]-origin)%n for i in range(n)]
        return relation(sum(1<<u for u in p[:h]),p[0],p[h-1],p[h],p[-1])
    return (permits,relation) if with_relation else permits


def controls(work,program,prescribed):
    rng=Random(688)
    for n in (5,7,9):
        h=n//2
        masks=[sum(1<<a for a in v) for v in combinations(range(n),h)]
        rng.shuffle(masks)
        priority={m:i for i,m in enumerate(masks)}
        links={m:sum(1<<x for x in range(n) if not m>>x&1 and rng.randrange(7)) for m in masks}
        mark_rng=Random(689+n)
        raw_ends={(m,a):sum(1<<b for b in range(n) if m>>b&1 and b!=a and mark_rng.randrange(3))
                  for m in masks for a in range(n) if m>>a&1}
        ends={(m,a):sum(1<<b for b in range(n) if choices>>b&1 and
                       raw_ends[reflect(n,h,m),(h-1-b)%n]>>((h-1-a)%n)&1)
              for (m,a),choices in raw_ends.items()}
        graph=work/f'literal-graph{n}'
        with graph.open('w') as file:
            for m in masks:
                print(m,priority[reflect(n,h,m)],links[m],*(ends[m,a] for a in range(n) if m>>a&1),file=file)
        counts=[0,0]
        fixed={(width,offset):[0,0] for width in range(1,min(h,3)+1) for offset in range(n)}
        priced=[0,0]
        marks=work/f'physical-control-{n}'
        four=literal_marks(n,masks,links,ends,marks) if h>=4 else None
        inverses=[0,0]
        mid=inverse_middle_control(n,masks,links,ends) if n%4==1 else None
        raw={m:[0,0] for m in masks}
        min_mid={m:[0,0] for m in masks}
        for p in permutations(range(n)):
            root=sum(1<<x for x in p[:h])
            least=n*factorial(n)
            for o in range(n):
                mask=sum(1<<((p[(o+j)%n]-o)%n) for j in range(h))
                mir=reflect(n,h,mask)
                before=(p[(o-1)%n]-o)%n
                after=(h-1-(p[(o+h)%n]-o))%n
                if not (links[mask]>>before&1 and links[mir]>>after&1):
                    break
                least=min(least,priority[mask],priority[mir])
            else:
                sign=sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
                counts[sign]+=1
                if four and all(four(p,s*2*h) for s in (-1,1)):
                    priced[sign]+=1
                for width in range(1,min(h,3)+1):
                    if p[width-1]!=(p[0]+width-1)%n:
                        break
                    fixed[width,p[0]][sign]+=1
                if mid:
                    inverses[sign]+=mid[2](p)
                if least==min(priority[root],priority[reflect(n,h,root)]):
                    raw[root][sign]+=1
                    if mid: min_mid[root][sign]+=mid[2](p,least)
        values=subprocess.check_output([str(program),str(n),str(graph),'0','-1','1'],text=True).split()
        assert [int(values[6]),int(values[8])]==counts
        if four:
            words=subprocess.check_output([str(program),str(n),str(graph),'0','-1','1','--marks',str(marks),'4'],
                                          text=True).split()
            assert [int(words[6]),int(words[8])]==priced
            print('Literal four consecutive omissions, sites',n,'even and odd',*priced,flush=True)
        for (width,offset),expected in fixed.items():
            assert list(prescribed_counts(prescribed,graph,n,width,offset)[1:])==expected
        roots=work/'test-roots'
        roots.write_text('\n'.join(map(str,masks))+'\n')
        parsed={m:[even,odd] for m,even,odd in (map(int,row.split()) for row in
                subprocess.check_output([str(program),str(n),str(graph),'--roots',str(roots),'1'],text=True).splitlines())}
        assert parsed==raw
        print('Literal full-board and minimum-root trace, sites',n,'even',counts[0],'odd',counts[1],flush=True)
        if mid:
            words=subprocess.check_output([str(program),str(n),str(graph),'0','-1','1','--middle',
                                           str(mid[0]),str(mid[1])],text=True).split()
            assert [int(words[6]),int(words[8])]==inverses
            result=subprocess.check_output([str(program),str(n),str(graph),'--roots',str(roots),'1','--middle',
                                            str(mid[0]),str(mid[1])],text=True)
            assert {m:[e,d] for m,e,d in (map(int,l.split()) for l in result.splitlines())}==min_mid
            print('Literal inverse midpoint projections, sites',n,'even and odd',*inverses,flush=True)


def graphs(work):
    for name in (BASE_ARCHIVE,SOURCE_ARCHIVE,NINE):
        assert sha256((PROJECT/name).read_bytes()).hexdigest()==ARCHIVES[name]
    extract_hall(work)
    source=work/'signed-root-counts.cpp'
    contents=source.read_text()
    assert contents.count('cap<37||cap>39')==1
    source.write_text(contents.replace('cap<37||cap>39','cap<36||cap>39'))
    generator,descent=work/'raw',work/'descend'
    build(source,generator)
    build(PROJECT/'verify_twentyone_window_descent.cpp',descent)
    for cap,threshold in ((36,0),(37,120),(38,108)):
        graph=work/f'graph{cap}'
        subprocess.run([str(generator),str(work),str(cap),str(graph),str(work/'roots')],check=True)
        command=[str(descent),'21',str(graph),str(threshold),str(work/f'fixed{cap}'),'fixed']
        if cap>36:
            command.append(str(work/f'fixed{cap-1}'))
        subprocess.run(command,check=True)


def full(program,work,cap,workers):
    size=154404 if cap==37 else 66948
    def part(lo):
        hi=min(lo+2048,size)
        words=subprocess.check_output([str(program),'21',str(work/f'fixed{cap}'),str(lo),str(hi),'1'],text=True).split()
        assert words[:6]==['Roots',str(lo),str(hi),'of',str(size),'even'] and words[7]=='odd'
        return lo, (int(words[6]),int(words[8]))
    outputs={}
    with ThreadPoolExecutor(workers) as pool:
        futures=[pool.submit(part,lo) for lo in range(0,size,2048)]
        for f in as_completed(futures):
            lo,counts=f.result()
            outputs[lo]=counts
    assert sorted(outputs)==list(range(0,size,2048))
    return tuple(map(sum,zip(*outputs.values())))


def known_survivor(work,cap):
    if cap==37:
        row=list(map(int,(PROJECT/'twentyone_reflection_words.txt').read_text().splitlines()[6].split()))
        board,word=row[:21],row[22:]
        assert row[21]==len(word)==31
    else:
        _,board,word=(PROJECT/'twentyone_rotation_support_words.txt').read_text().splitlines()[18].split('|')
        board=list(map(int,board.split()))
        word=list(map(int,word.split()))
        assert len(word)==36
    original=board.copy()
    for v in word: turn(board,abs(v)-1,4,1 if v>0 else -1)
    assert board==list(range(21))
    d2=sum(outgoing_counts(minimum_lift(original)))
    assert d2//3+d2%3==len(word)
    graph={int(a[0]):int(a[2]) for line in (work/f'fixed{cap}').read_text().splitlines()
           if (a:=line.split())}
    # Use the displayed entries as the position map of the inverse board.
    for o in range(21):
        m=sum(1<<((original[(o+i)%21]-o)%21) for i in range(10))
        assert graph.get(m,0)>>((original[(o-1)%21]-o)%21)&1
        assert graph.get(reflect(21,10,m),0)>>((9+o-original[(o+10)%21])%21)&1
    print('All-window survivor with exact distance',len(word),'adjacent distance',d2,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--controls',action='store_true')
    parser.add_argument('--middle',action='store_true',help='also check inverse windows at the joining edge')
    parser.add_argument('--four-marks',type=Path,metavar='TABLE_DIRECTORY',
                        help='also impose physical prices on four successive omissions in both directions')
    args=parser.parse_args()
    if args.workers<=0:
        parser.error('Choose a positive worker count.')
    with TemporaryDirectory() as temp:
        work=Path(temp)
        program=work/'geodesic-trace'
        prescribed=work/'prescribed-walk'
        build(Path(__file__).with_suffix('.cpp'),program)
        build(PROJECT/'verify_twentyone_six_run_walk.cpp',prescribed)
        controls(work,program,prescribed)
        if args.controls:
            return
        graphs(work)
        prices=build_marked_prices(work,args.four_marks) if args.four_marks else None
        for offset,expected in [(9,(1180,233971198710,233971198709)),(10,(1322,381703387042,381703387040))]:
            result=prescribed_counts(prescribed,work/'fixed37',21,6,offset)
            assert result==expected
            print('Six prescribed consecutive ranks, offset',offset,'live masks, even and odd',*result,flush=True)
        total=0
        for cap in (37,38):
            known_survivor(work,cap)
            values=full(program,work,cap,args.workers)
            assert values=={37:(529856096671264765,529856096671263727),
                            38:(29320339091832121,29320339091831793)}[cap]
            print('Budget',cap,'all roots even and odd',*values,flush=True)
            extra=[]
            if args.middle:
                lo,hi=(124,183) if cap==37 else (135,179)
                extra=['--middle',str(lo),str(hi)]
            if prices:
                marks=write_marks(prices,cap,work/f'fixed{cap}',work)
                extra+=['--marks',str(marks),'4']
            if extra:
                words=subprocess.check_output([str(program),'21',str(work/f'fixed{cap}'),'0','-1',
                                               str(args.workers),*extra],text=True).split()
                further=(int(words[6]),int(words[8]))
                assert all(v<=u for v,u in zip(further,values))
                if args.middle and not prices:
                    assert further=={37:(526768231189127718,526768231189126770),
                                     38:(28773220307140043,28773220307139958)}[cap]
                if args.middle and prices:
                    assert further=={37:(521451839948903534,521451839948900764),
                                     38:(28233191902323460,28233191902322824)}[cap]
                values=further
                print('Budget',cap,'additional joint restrictions, even and odd',*values,flush=True)
            total+=values[cap%2]
        print('All-window signed coverage at least',factorial(21)-total,'of',factorial(21),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
