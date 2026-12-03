"""Certify overlapping rank windows with their entering and leaving sites."""
import argparse
from collections import deque
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import struct
import subprocess

from verify_twentyone_adjacent_layers import PROJECT, build
from verify_twentyone_geodesic_trace import graphs
from verify_twentyone_window_travel import build_marked_prices, reflect, write_marks
from wrapped4_single_site import turn


def read_graph(path):
    rows={}
    for line in path.read_text().splitlines():
        m,_,steps,*ends=map(int,line.split())
        red=[a for a in range(m.bit_length()) if m>>a&1]
        assert len(red)==len(ends)
        rows[m]=(steps,dict(zip(red,ends)))
    return rows


def read_edges(path):
    rows={}
    for line in path.read_text().splitlines():
        m,*allowed=map(int,line.split())
        reds=[a for a in range(m.bit_length()) if m>>a&1]
        assert len(reds)==len(allowed)
        rows[m]=dict(zip(reds,allowed))
    return rows


def controls(work,program):
    # Each pass independently projects complete labeled boards at seven sites.
    n=7
    h=n//2
    rng=Random(695)
    boards=list(permutations(range(n)))
    masks=sorted(sum(1<<x for x in v) for v in combinations(range(n),h))
    sites=set(range(n))
    turns=[]
    for i in range(n):
        for direction in (-1,1):
            g=list(range(n))
            turn(g,i,4,direction)
            turns.append(tuple(g))
    distances={boards[0]:0}
    queue=deque(distances)
    while queue:
        p=queue.popleft()
        for g in turns:
            q=tuple(g[x] for x in p)
            if q not in distances:
                distances[q]=distances[p]+1
                queue.append(q)
    assert len(distances)==len(boards)
    def window(p,o):
        v=tuple((p[(o+j)%n]-o)%n for j in range(n))
        return sum(1<<x for x in v[:h]),v[0],v[h-1],v[h],v[-1]
    masks_of={p:tuple(window(p,k) for k in range(n)) for p in boards}
    def reflected_tuple(t):
        m,a,b,c,z=t
        f=lambda x:(h-1-x)%n
        return reflect(n,h,m),f(b),f(a),f(z),f(c)
    def empty():
        return {m:[0,{a:0 for a in sites if m>>a&1}] for m in masks}
    prev=None
    for cap in (2,3,4):
        distant={p for p in boards if distances[p]>cap and (distances[p]-cap)%2==0}
        true={masks_of[p][0] for p in distant}
        raw=empty()
        marks=set()
        marks_path=work/f'physical-marks-{cap}'
        raw_path=work/f'physical-raw-{cap}'
        for m,a,b,c,z in true:
            raw[m][0]|=1<<z
            raw[m][1][a]|=1<<b
        with marks_path.open('wb') as file, raw_path.open('w') as graph:
            file.write(struct.pack('=II',0x57344d4b,n))
            for m,(steps,ends) in raw.items():
                print(m,masks.index(reflect(n,h,m)),steps,*ends.values(),file=graph)
                if not steps:
                    continue
                file.write(struct.pack('=I',m))
                blue=sorted(sites-set(ends))
                for a in ends:
                    for b in ends:
                        for z in blue:
                            v=0
                            for j,c in enumerate(blue):
                                key=m,a,b,c,z
                                if c!=z and a!=b and (key in true or rng.randrange(6)==0):
                                    marks.add(key)
                                    v|=1<<j
                            file.write(struct.pack('=H',v))
        result=work/f'physical-slide-{cap}'
        edges_path=work/f'physical-edges-{cap}'
        args=[str(program),str(n),str(raw_path),str(marks_path),str(result),str(edges_path)]
        if prev:
            args.append(str(prev))
        subprocess.run(args,check=True,stdout=subprocess.DEVNULL)

        def pulling(g,state):
            m,a,c=state
            return sum(1<<g[s] for s in sites if m>>s&1),g[a],g[c]
        rows={(m,a,b) for m,(ss,ee) in raw.items() for a,partners in ee.items()
              for b in sites if ss and partners>>b&1}
        steps={(m,z) for m,(ss,ee) in raw.items() for z in sites if ss>>z&1}
        edge={(m,a,c) for m,(ss,ee) in raw.items() for a in ee for c in sites-set(ee) if ss}
        if prev:
            old=read_edges(prev)
            allowed={(m,a,c) for m,v in old.items() for a,x in v.items() for c in sites if x>>c&1}
            edge={s for s in edge if all(pulling(g,s) in allowed for g in turns)}
        def reflected_rows(rows,steps):
            live={m for m,z in steps}
            out={(m,a,b) for m,a,b in rows if m in live and reflect(n,h,m) in live and
                 (reflect(n,h,m),(h-1-b)%n,(h-1-a)%n) in rows}
            live={m for m,a,b in out}
            return out,{s for s in steps if s[0] in live}
        rows,steps=reflected_rows(rows,steps)
        while True:
            after,before,keep_ends,keep_steps=set(),set(),set(),set()
            for windows in masks_of.values():
                m,a,b,c,z=windows[0]
                before_m,first,_,next_rank,_=windows[-1]
                outgoing=m,a,c
                previous=before_m,first,next_rank
                if (outgoing not in edge or previous not in edge or (m,a,b) not in rows or
                    windows[0] not in marks or reflected_tuple(windows[0]) not in marks):
                    continue
                for o in (1,n-h,0,h):
                    mm,_,_,_,zz=windows[o]
                    target=windows[(o+h)%n][0]
                    if (mm,zz) not in steps or (reflect(n,h,target),(n-2-zz)%n) not in steps:
                        break
                else:
                    after.add(outgoing)
                    before.add(previous)
                    keep_ends.add((m,a,b))
                    keep_steps.add((m,z))
            following=after&before
            keep_ends,keep_steps=reflected_rows(keep_ends,keep_steps)
            if (following,keep_ends,keep_steps)==(edge,rows,steps):
                break
            edge,rows,steps=following,keep_ends,keep_steps
        actual=read_edges(edges_path)
        graph=read_graph(result)
        assert {(m,a,c) for m,v in actual.items() for a,x in v.items() for c in sites if x>>c&1}==edge
        assert {(m,a,b) for m,(_,ends) in graph.items() for a,x in ends.items() for b in sites if x>>b&1}==rows
        assert {(m,z) for m,(s,_) in graph.items() for z in sites if s>>z&1}==steps
        for p in distant:
            for m,a,b,c,z in masks_of[p]:
                assert (m,a,c) in edge and (m,a,b) in rows and (m,z) in steps
        print('Seven-site budget',cap,'distant labeled boards',len(distant),'sliding edges',len(edge),flush=True)
        prev=edges_path


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tables',type=Path,nargs='?')
    parser.add_argument('--quotient',action='store_true',help='also propagate prices under all physical turns')
    parser.add_argument('--consecutive',action='store_true',help='also count the signed walks with every consecutive omission pair')
    parser.add_argument('--triples',action='store_true',help='also enforce overlapping triples of omitted sites')
    parser.add_argument('--nine-routes',action='store_true',help='price nine gathering routes in each triple test')
    parser.add_argument('--four-sites',action='store_true',help='retain all four named sites during physical descent')
    parser.add_argument('--four-site-walks',action='store_true',help='require both adjacent extensions of each four-site state')
    parser.add_argument('--reconstructed-roots',action='store_true',help='reconstruct and physically certify the selected canonical roots')
    parser.add_argument('--additional-root-walks',action='store_true',help='replay the second ledger of canonical roots')
    parser.add_argument('--forward-root-exclusions',action='store_true',help='reprice even roots and remove their forward-minimum walks')
    parser.add_argument('--priority-masks',action='store_true',help='propagate the proved priority floors and count the resulting signed exclusions')
    parser.add_argument('--inverse-four-sites',action='store_true',help='require one common four-site state at each inverse midpoint window')
    parser.add_argument('--full-even-inverse',action='store_true',help='count all even paths with joint inverse midpoint witnesses')
    parser.add_argument('--full-priority-even',action='store_true',help='count all even walks on the priority-filtered graph')
    parser.add_argument('--exact-travel',action='store_true',help='retain exact label travel in the signed half-walk counts')
    parser.add_argument('--deep-travel',action='store_true',help='also enforce eight to ten omissions on nested origin sets')
    parser.add_argument('--inverse-endpoints',action='store_true',help='also test inverse memberships and endpoint ranks on all 64 exact-travel origin pairs per sign')
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    if args.workers<1: parser.error('Expected a positive worker count.')
    if args.inverse_endpoints:args.deep_travel=True
    if args.deep_travel:args.exact_travel=True
    if args.additional_root_walks: args.reconstructed_roots=True
    if args.full_priority_even or args.exact_travel:args.priority_masks=True
    if args.reconstructed_roots or args.forward_root_exclusions or args.priority_masks or args.inverse_four_sites or args.full_even_inverse: args.four_site_walks=True
    if args.four_site_walks: args.four_sites=True
    if args.four_sites: args.nine_routes=True
    if args.nine_routes: args.triples=True
    if args.consecutive or args.triples: args.quotient=True
    with TemporaryDirectory() as temp:
        work=Path(temp)
        program=work/'sliding'
        build(Path(__file__).with_suffix('.cpp'),program)
        controls(work,program)
        if args.quotient:
            from verify_twentyone_pair_quotient import compile_program, small, verify
            from verify_twentyone_odd_frontier import extract_hall
            extract_hall(work)
            quotient=compile_program(work)
            small(work,quotient)
        if args.consecutive or args.four_site_walks:
            import verify_twentyone_consecutive_trace as consecutive
            trace=work/'consecutive-trace'
            build(PROJECT/'verify_twentyone_consecutive_trace.cpp',trace)
            graded=None
            if args.exact_travel:
                graded=work/'graded-walks'
                build(PROJECT/'verify_twentyone_exact_travel_trace.cpp',graded)
            consecutive.controls(work,trace,graded)
            if args.priority_masks:
                from verify_twentyone_priority_masks import turn_controls, verify_priority_counts
                turn_controls()
                consecutive.long_mark_controls(work,trace)
                if args.exact_travel:consecutive.long_mark_controls(work,trace,15)
                if args.deep_travel:consecutive.long_mark_controls(work,trace,21,graded)
        if args.triples:
            from verify_twentyone_three_omissions import controls as triple_controls
            triples=work/'triple-omissions'
            build(PROJECT/'verify_twentyone_three_omissions.cpp',triples)
            triple_controls(work,triples)
        if args.four_sites:
            from verify_twentyone_four_site_descent import controls as four_controls
            four=work/'four-site-descent'
            build(PROJECT/'verify_twentyone_four_site_descent.cpp',four)
            four_controls(work,four,args.four_site_walks)
        if args.reconstructed_roots or args.forward_root_exclusions:
            from verify_twentyone_root_walks import controls as root_controls, verify_claims, verify_forward_exclusions
            root_program=work/'root-walks'
            build(PROJECT/'verify_twentyone_root_walks.cpp',root_program)
            root_controls(work,root_program)
        if not args.tables:
            return
        graphs(work)
        prices=build_marked_prices(work,args.tables)
        for cap in (36,37,38):
            src=work/f'fixed{cap}'
            marks=write_marks(prices,cap,src,work) if cap>36 else '-'
            cmd=[str(program),'21',str(src),str(marks),str(work/f'slide{cap}'),str(work/f'edges{cap}')]
            if cap>36:
                cmd.append(str(work/f'edges{cap-1}'))
            result=subprocess.check_output(cmd,text=True)
            last=result.splitlines()[-1]
            sizes=tuple(int(last.split()[i]) for i in (3,5,8,11))
            assert sizes=={36:(260978,2605761,21049021,23773976),37:(154404,1376582,11910011,11513858),
                           38:(66948,515701,4884509,3833943)}[cap]
            print('Budget',cap,last,flush=True)
        if args.quotient:
            verify(work,args.tables,quotient)
        if args.triples:
            for cap in (36,37,38):
                marks='-' if cap==36 else str(work/f'marks-{cap}.bin')
                if args.nine_routes:
                    marks=str(write_marks(prices,cap,work/f'fixed{cap}',work,alternatives=8))
                cmd=[str(triples),'21',str(work/f'slide{cap}'),marks,str(work/f'quotient{cap}'),
                     str(work/f'triple-graph{cap}'),str(work/f'triple-rows{cap}')]
                if cap>36: cmd.append(str(work/f'triple-rows{cap-1}'))
                result=subprocess.check_output(cmd,text=True).splitlines()[-1]
                counts=tuple(int(result.split()[i]) for i in (3,5,8,10))
                if args.nine_routes:
                    expected={36:(260978,2603156,21041859,210533696),
                              37:(154404,1376480,11904416,95194389),
                              38:(66948,515701,4881486,28413775)}
                else:
                    expected={36:(260978,2605547,21049021,218083263),
                              37:(154404,1376564,11909653,95772148),
                              38:(66948,515701,4884161,28453548)}
                assert counts==expected[cap]
                print('Three successive omissions at budget',cap,result,flush=True)
        if args.four_sites:
            for cap in (36,37,38):
                cmd=[str(four),*(['--closure'] if args.four_site_walks else []),'21',str(work/f'triple-graph{cap}'),str(work/f'marks-8-{cap}.bin'),
                     str(work/f'quotient{cap}'),str(work/f'triple-rows{cap}'),str(work/f'four-{cap}.bin')]
                if cap>36:cmd.extend([str(work/f'triple-graph{cap-1}'),str(work/f'four-{cap-1}.bin')])
                result=subprocess.check_output(cmd,text=True)
                lines=result.splitlines();fields=lines[0].split()
                expected={36:(1642247335,1642247335),37:(700139906,686473140),
                          38:(187728945,185428259 if args.four_site_walks else 185504693)}
                assert (int(fields[4]),int(fields[9]))==expected[cap]
                if args.four_site_walks:
                    removed={36:[0],37:[1265903,66400,688,0],38:[108472,4362,10,0]}
                    assert [int(line.split()[-1]) for line in lines[1:-1]]==removed[cap]
                    assert int(lines[-1].split()[-1])=={36:1642247335,37:685140149,38:185315415}[cap]
                print('Budget',cap,result.rstrip(),flush=True)
                if args.four_site_walks and cap>36:
                    projection=subprocess.check_output([str(four),'--project','21',str(work/f'triple-graph{cap}'),
                        str(work/f'four-{cap}.bin'),str(work/f'walk-graph{cap}'),str(work/f'walk-edges{cap}'),
                        str(work/f'walk-marks{cap}.bin')],text=True)
                    assert tuple(map(int,projection.split()[-4:]))=={37:(154404,1376405,11892615,11465987),
                                                                    38:(66948,515701,4870446,3828698)}[cap]
                    print('Budget',cap,projection.rstrip(),flush=True)
            if args.four_site_walks:
                from verify_twentyone_geodesic_trace import remaining
                from verify_twentyone_odd_frontier import TRACE_EXTENSIONS
                record,digest,count,_=TRACE_EXTENSIONS[38]
                assert sha256(record.read_bytes()).hexdigest()==digest
                old={int(row.split()[0]) for row in record.read_text().splitlines()}
                roots=set(remaining(work/'graph38',38))
                assert len(old)==count and old<=roots and 424896 in roots-old
                assert len(roots-old-{424896})==24919
                # Keep the original priority order and its reflection indices
                # when projecting the surviving four-site states.
                def priorities(file):
                    return [row.split(None,2)[:2] for row in file.read_bytes().splitlines()]
                assert priorities(work/'graph38')==priorities(work/'walk-graph38')
                selected=work/'four-site-root'
                selected.write_text('424896\n')
                result=subprocess.check_output([trace,'21',work/'walk-graph38',work/'walk-edges38',
                    '--roots',selected,'1','135','179',work/'walk-marks38.bin','4'],text=True)
                assert result.splitlines()[-1].split()==['424896','0','0']
                print('Canonical four-site root',result.splitlines()[-1],flush=True)
            if args.inverse_four_sites:
                earlier=work/'baseline-four-trace'
                build(PROJECT/'verify_twentyone_geodesic_trace.cpp',earlier)
                for cap,size,lo,hi in ((37,512,124,183),(38,1024,135,179)):
                    def live_masks(path):
                        return [int(r[0]) for row in path.read_bytes().splitlines() if (r:=row.split()) and int(r[2])]
                    assert live_masks(work/f'fixed{cap}')==live_masks(work/f'walk-graph{cap}')
                    walk=[trace,'21',work/f'walk-graph{cap}',work/f'walk-edges{cap}','0',str(size),'1',
                          str(lo),str(hi),work/f'walk-marks{cap}.bin','4']
                    if cap==37:
                        old=[earlier,'21',work/'fixed37','0','512','1','--middle','124','183',
                             '--marks',work/'marks-37.bin','4']
                    else:
                        old=walk
                    values=[]
                    for command in (old,[*walk,'--inverse-marks']):
                        fields=subprocess.check_output(command,text=True).splitlines()[-1].split()
                        values.append((int(fields[fields.index('even')+1]),int(fields[fields.index('odd')+1])))
                    assert values=={37:[(1439460264220596,1439460264220438),(1341840952006998,1341840952006808)],
                                    38:[(316200278622890,316200278622358),(316095545548294,316095545547834)]}[cap]
                    print('Inverse four-site sample, budget',cap,'roots',size,'before and after',*values,flush=True)
            if args.full_even_inverse:
                result=subprocess.check_output([trace,'21',work/'walk-graph38',work/'walk-edges38','0','-1',
                    str(args.workers),'135','179',work/'walk-marks38.bin','4','--inverse-marks'],text=True)
                row=result.splitlines()[-1].split()
                assert row==['Roots','0','66948','even','26283834113709066','odd','26283834113714087']
                print('Full joint inverse midpoint count at budget 38',*row,flush=True)
            if args.reconstructed_roots:
                verify_claims(work,args.tables,args.workers,args.additional_root_walks)
            if args.forward_root_exclusions:
                verify_forward_exclusions(work,args.tables,args.workers,trace)
            if args.priority_masks:
                verify_priority_counts(work,work,four,trace,args.workers)
            if args.exact_travel:
                from verify_twentyone_priority_masks import exact_travel_counts
                exact_travel_counts(work,trace,graded,args.workers,args.deep_travel,args.inverse_endpoints)
            if args.full_priority_even:
                from verify_twentyone_priority_masks import origin_counts, prefix_masks
                group=prefix_masks(work/'walk-graph38',1024)
                sample=origin_counts(work,work,trace,38,group,4,args.workers,True)
                assert sample==312871840267178
                row=subprocess.check_output([trace,'21',work/'priority-projected38',work/'priority-edges38',
                        '0','-1',str(args.workers),'135','179',work/'priority-projected38.bin','4','--inverse-marks'],
                        text=True).splitlines()[-1].split()
                assert row==['Roots','0','66800','even','26233151354773594','odd','26233151354782279']
                debit=verify_forward_exclusions(work,args.tables,args.workers,trace,work)
                assert int(row[4])-sample+309940449308930-debit==26230219642359768
                print('All priority-filtered even origins, candidate upper bound',26230219642359768,flush=True)
        if args.consecutive:
            for cap,lo,hi in ((37,124,183),(38,135,179)):
                graph=work/(f'triple-graph{cap}' if args.triples else f'slide{cap}')
                marks=work/(f'four-{cap}.bin' if args.four_sites else
                            f'marks-8-{cap}.bin' if args.nine_routes else f'marks-{cap}.bin')
                edges=work/f'quotient{cap}'
                if args.four_site_walks:
                    graph,edges,marks=work/f'walk-graph{cap}',work/f'walk-edges{cap}',work/f'walk-marks{cap}.bin'
                result=subprocess.check_output([str(trace),'21',str(graph),str(edges),
                         '0','-1',str(args.workers),str(lo),str(hi),str(marks),'4',
                         *(['--inverse-marks'] if args.inverse_four_sites else [])],text=True)
                if cap==37 and not args.triples:
                    lines=result.splitlines()
                    assert tuple(int(lines[0].split()[i]) for i in (3,5,9))==(11546920,33522,43238)
                    assert lines[-1].split()==['Roots','0','154404','even','516104092055917517','odd','516104092055920314']
                    prefix=subprocess.check_output([trace,'21',graph,edges,'0','512',str(args.workers),
                                                    str(lo),str(hi),marks,'4'],text=True).splitlines()[-1].split()
                    assert prefix==['Roots','0','512','even','1379422804295502','odd','1379422804294886']
                    print('Budget 37, first 512 plain masks',*prefix,flush=True)
                if cap==37 and args.nine_routes and not args.four_sites:
                    row=result.splitlines()[-1].split()
                    assert row==['Roots','0','154404','even','514977551634968683','odd','514977551634973408']
                    prefix=subprocess.check_output([trace,'21',graph,edges,'0','512',str(args.workers),
                                                    str(lo),str(hi),marks,'4'],text=True).splitlines()[-1].split()
                    assert prefix==['Roots','0','512','even','1373633603324950','odd','1373633603324650']
                    print('Budget 37, first 512 nine-route masks',*prefix,flush=True)
                if cap==37 and args.four_sites and not args.four_site_walks:
                    lines=result.splitlines()
                    assert tuple(int(lines[0].split()[i]) for i in (3,5,9))==(11545932,33020,42786)
                    assert lines[-1].split()==['Roots','0','154404','even','511292295342424666','odd','511292295342414334']
                    prefix=subprocess.check_output([trace,'21',graph,edges,'0','512',str(args.workers),
                                                    str(lo),str(hi),marks,'4'],text=True).splitlines()[-1].split()
                    assert prefix==['Roots','0','512','even','1349932826726450','odd','1349932826725362']
                    print('Budget 37, first 512 four-site masks',*prefix,flush=True)
                if cap==37 and args.four_site_walks and not args.inverse_four_sites:
                    lines=result.splitlines()
                    assert lines[-1].split()==['Roots','0','154404','even','509676747188079172','odd','509676747188088393']
                    prefix=subprocess.check_output([trace,'21',graph,edges,'0','512',str(args.workers),
                                    str(lo),str(hi),marks,'4'],text=True).splitlines()[-1].split()
                    assert prefix==['Roots','0','512','even','1341991278813930','odd','1341991278813860']
                    assert 509676747188088393-1341991278813860+1274496763483224-18293708035144==509590958964722613
                    print('Budget 37, first 512 forward-closure masks',*prefix,flush=True)
                if cap==38:
                    lines=result.splitlines()
                    transitions=(3853470,24772,36852) if args.four_site_walks else (3853470,19563,31198)
                    assert tuple(int(lines[0].split()[i]) for i in (3,5,9))==transitions
                    if not args.triples:
                        assert lines[-1].split()==['Roots','0','66948','even','26356552630599503','odd','26356552630602059']
                    elif args.nine_routes and not args.four_sites:
                        assert lines[-1].split()==['Roots','0','66948','even','26348395703748619','odd','26348395703751228']
                    elif args.four_sites and not args.four_site_walks:
                        assert lines[-1].split()==['Roots','0','66948','even','26300879040976549','odd','26300879040981124']
                    elif args.four_site_walks and not args.inverse_four_sites:
                        assert lines[-1].split()==['Roots','0','66948','even','26285617092222828','odd','26285617092227455']
                print('Budget',cap,result.rstrip(),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
