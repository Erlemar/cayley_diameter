"""Compare reconstruction from prescribed window roots with direct permutation enumeration."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import combinations, permutations
import os
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_adjacent_layers import PROJECT, build
from verify_twentyone_geodesic_trace import literal_marks
from verify_twentyone_window_travel import reflect


def controls(work, program):
    n, h = 9, 4
    rng = Random(716)
    masks = [sum(1 << x for x in red) for red in combinations(range(n), h)]
    rng.shuffle(masks)
    index = {m: i for i, m in enumerate(masks)}
    priority = {m: min(index[m], index[reflect(n,h,m)]) for m in masks}
    links = {m: sum(1 << z for z in range(n) if not m >> z & 1 and rng.randrange(22)) for m in masks}
    ends = {(m,a): sum(1 << b for b in range(n) if m >> b & 1 and a != b)
            for m in masks for a in range(n) if m >> a & 1}
    slide = {(m,a): sum(1 << c for c in range(n) if not m >> c & 1 and rng.randrange(21))
             for m, a in ends}
    graph, edges, table, roots = (work / name for name in ('root-graph', 'root-edges', 'root-marks', 'root-list'))
    with graph.open('w') as g, edges.open('w') as e:
        for m in masks:
            red = [a for a in range(n) if m >> a & 1]
            print(m, index[reflect(n,h,m)], links[m], *(ends[m,a] for a in red), file=g)
            print(m, *(slide[m,a] for a in red), file=e)
    _, marked = literal_marks(n, masks, links, ends, table, with_relation=True)
    roots.write_text(''.join(str(m) + '\n' for m in masks))

    def all_windows(p):
        priorities = []
        for o in range(n):
            local = [(p[(o+j)%n]-o)%n for j in range(n)]
            m = sum(1 << x for x in local[:h])
            a,b,c,z = local[0],local[h-1],local[h],local[-1]
            reflected = reflect(n,h,m)
            mirror = lambda x: (h-1-x)%n
            if not (links[m] >> z & 1 and links[reflected] >> mirror(c) & 1 and
                    slide[m,a] >> c & 1 and slide[reflected,mirror(b)] >> mirror(z) & 1 and
                    marked(m,a,b,c,z)):
                return None
            priorities.append(priority[m])
        return min(priorities)

    expected = [set(),set()]
    forward_only = [set(),set()]
    for p in permutations(range(n)):
        travel = sum(min(abs(x-i),n-abs(x-i)) for i,x in enumerate(p))
        if not 17 <= travel <= 23:
            continue
        root = sum(1 << x for x in p[:h])
        if all_windows(p) != priority[root]:
            continue
        inverse = tuple(p.index(i) for i in range(n))
        other = all_windows(inverse)
        if other is None:
            continue
        sign = sum(x > y for j,x in enumerate(p) for y in p[j+1:]) % 2
        forward_only[sign].add((root, *p))
        if other >= priority[root]:
            expected[sign].add((root, *p))
    for sign in (0,1):
        joins = []
        for extra in ([],['--indexed'],['--inverse-halves']):
            result = subprocess.check_output([program,'9',graph,edges,table,roots,'17','23',str(sign),
                                              '1000000','--boards',*extra],text=True).splitlines()
            actual = [tuple(map(int, row.split()[1:])) for row in result if row.startswith('B ')]
            checks = [row.split() for row in result if row.startswith('Root ')]
            assert len(actual) == len(set(actual)) and set(actual) == expected[sign] and actual
            counts = Counter(row[0] for row in actual)
            assert len(checks) == len(masks)
            for fields, mask in zip(checks,masks):
                assert int(fields[1]) == mask and fields[2] == 'complete' and int(fields[-1]) == counts[mask]
            joins.append(sum(int(fields[9]) for fields in checks))
        assert joins[2] <= joins[1] < joins[0]
        print('Nine-site physical root enumeration, sign', sign, 'boards', len(actual), 'joins', *joins, flush=True)
        result = subprocess.check_output([program,'9',graph,edges,table,roots,'17','23',str(sign),
                                          '1000000','--boards','--indexed','--forward-minimum'],text=True)
        actual = [tuple(map(int,row.split()[1:])) for row in result.splitlines() if row.startswith('B ')]
        assert len(actual)==len(set(actual))
        assert set(actual)==forward_only[sign], (len(actual),len(forward_only[sign]),list(forward_only[sign]-set(actual))[:1])
        assert expected[sign]<=set(actual)
        print('Nine-site forward minimum alone, sign',sign,'boards',len(actual),flush=True)


def physical_program(directory):
    program = directory / 'price-root'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-pthread','-O3','-DWRAPPED4_PHYSICAL_ROOTS',
                    PROJECT/'verify_twentyone_root_walks.cpp',PROJECT/'verify_twentyone_rotation_charts.cpp',
                    '-o',program], check=True)
    return program


def verify_claims(work, tables, workers, additional=False):
    from verify_twentyone_geodesic_trace import remaining
    from verify_twentyone_odd_frontier import TRACE_EXTENSIONS
    from verify_twentyone_travel_ranges import prepare_physical
    record = PROJECT / 'twentyone_reconstructed_roots.tsv'
    assert sha256(record.read_bytes()).hexdigest() == '76909777b9fd2c217174a38db916ac3105b95ed812e0014e35079d66c97012e4'
    base = {37: {},38: {}}
    for line in record.read_text().splitlines():
        cap, mask, *counts = map(int, line.split())
        assert len(counts) == 5 and mask not in base[cap] and all(c >= 0 for c in counts)
        base[cap][mask] = tuple(counts)
    assert 424896 in base[38]
    claims=base
    methods={cap:{m:'plain' for m in group} for cap,group in base.items()}
    if additional:
        record=PROJECT/'twentyone_additional_root_walks.tsv'
        assert sha256(record.read_bytes()).hexdigest()=='5664738d86ca303e8cc080d7e4883a53fe36473b1dc73592088d00d1f2675d61'
        header,*lines=record.read_text().splitlines()
        assert header.split()==['cap','mask','method','visits','forward','backward','joins','terminals']
        claims={37:{},38:{}}
        for line in lines:
            c,m,mode,*fields=line.split()
            cap,mask=int(c),int(m)
            assert mode in ('plain','indexed','inverse') and mask not in (base[cap].keys()|claims[cap].keys())
            counts=tuple(map(int,fields))
            assert len(counts)==5 and min(counts)>=0
            claims[cap][mask]=counts
            methods[cap][mask]=mode
    with TemporaryDirectory(dir=work) as temp:
        prep = Path(temp)
        environment = prepare_physical(tables, {37,38}, False, prep)
        program = physical_program(prep)
        for cap, (file,digest,count,_) in TRACE_EXTENSIONS.items():
            prior = set(remaining(work/f'graph{cap}', cap))
            assert sha256(file.read_bytes()).hexdigest() == digest
            old = {int(row.split()[0]) for row in file.read_text().splitlines()}
            assert len(old) == count and old <= prior and claims[cap].keys() <= prior-old
            assert [r.split(None,2)[:2] for r in (work/f'graph{cap}').read_bytes().splitlines()] == [
                   r.split(None,2)[:2] for r in (work/f'walk-graph{cap}').read_bytes().splitlines()]

            def shard(job):
                mode,index=job
                chosen = sorted(m for m in claims[cap] if methods[cap][m]==mode)[index::workers]
                if not chosen:
                    return
                roots = prep / f'roots-{cap}-{mode}-{index}'
                roots.write_text(''.join(str(m)+'\n' for m in chosen))
                lo, hi = (124,183) if cap==37 else (135,179)
                result = subprocess.check_output([program,'21',work/f'walk-graph{cap}',work/f'walk-edges{cap}',
                        work/f'walk-marks{cap}.bin',roots,str(lo),str(hi),str(cap%2),'25000000','--physical',
                        *({'plain':[],'indexed':['--indexed'],'inverse':['--inverse-halves']}[mode])],
                        env=environment,cwd=prep,text=True)
                lines = [line.split() for line in result.splitlines() if line.startswith(('Root ','Open '))]
                assert len(lines) == len(chosen)
                for row,m in zip(lines,chosen):
                    assert row[:3] == ['Root',str(m),'complete'] and row[-2:] == ['open','0']
                    assert tuple(int(row[i]) for i in (4,6,7,9,11)) == claims[cap][m]

            with ThreadPoolExecutor(workers) as pool:
                list(pool.map(shard, ((mode,i) for mode in sorted({methods[cap][m] for m in claims[cap]})
                                      for i in range(workers))))
            totals = tuple(map(sum, zip(*claims[cap].values())))
            expected = {37: (20,9208895,2534055,761193,120197930,1576025),
                        38: (128,8959990,2917463,900137,244150269,1219321)}
            if additional:
                expected={37:(20,23225238,3253031,5386895,248242529,4925473),
                          38:(96,33021326,7580755,6498688,801551080,18228367)}
            assert (len(claims[cap]),*totals) == expected[cap]
            print('Budget',cap,'reconstructed roots',len(claims[cap]),'visits, halves, joins and physical terminals',
                  *totals,'roots still outstanding',len(prior-old-base[cap].keys()-claims[cap].keys()),flush=True)


def verify_forward_exclusions(work, tables, workers, trace, projected=None):
    from verify_twentyone_travel_ranges import prepare_physical
    name,digest=('twentyone_forward_root_exclusions.tsv','72e4c4046ea4cfbf2fb8181ec7f874b7c2550b7d1e1bd6c0eaf80ba019bd720e') if projected is None else (
                 'twentyone_priority_forward_roots.tsv','fd11652592ce54b8541588462d301db5e1292118d12c194530601f15bf44fb6b')
    record=PROJECT/name
    assert sha256(record.read_bytes()).hexdigest()==digest
    header,*lines=record.read_text().splitlines()
    assert header.split()==['mask','visits','forward','backward','joins','terminals',
                            *(['weight'] if projected is None else []),'even_walks','odd_walks']
    claims={}
    for line in lines:
        m,*counts=map(int,line.split())
        if projected is not None:counts.insert(5,2)
        assert len(counts)==8 and m not in claims and min(counts)>=0
        claims[m]=counts
    graph,edges,marks=(work/'walk-graph38',work/'walk-edges38',work/'walk-marks38.bin')
    pairs={m:reflect(21,10,m) for m in claims}
    assert len(set(pairs)|set(pairs.values()))==2*len(claims)==(24 if projected is None else 62)
    rows=[tuple(map(int,line.split()[:3])) for line in graph.read_bytes().splitlines()]
    for i,(m,mirror,steps) in enumerate(rows):
        if m in claims:
            assert steps and i<mirror and rows[mirror][0]==pairs[m] and rows[mirror][1]==i
    assert set(claims)<={m for m,_,steps in rows if steps}
    with TemporaryDirectory(dir=work) as temp:
        prep=Path(temp)
        environment=prepare_physical(tables,{38},False,prep)
        program=physical_program(prep)
        def shard(i):
            group=sorted(claims)[i::workers]
            if not group:return
            roots=prep/f'forward-roots-{i}'
            roots.write_text(''.join(f'{m}\n' for m in group))
            result=subprocess.check_output([program,'21',graph,edges,marks,roots,'135','179','0','12000000',
                                            '--physical','--indexed','--forward-minimum'],
                                           env=environment,cwd=prep,text=True)
            records=[s.split() for s in result.splitlines() if s.startswith(('Root ','Open '))]
            assert len(records)==len(group)
            for m,row in zip(group,records):
                assert row[:3]==['Root',str(m),'complete'] and row[-2:]==['open','0']
                assert [int(row[j]) for j in (4,6,7,9,11)]==claims[m][:5]
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(shard,range(workers)))
        roots=prep/'forward-root-pairs'
        masks=sorted(set(claims)|set(pairs.values()))
        roots.write_text(''.join(f'{m}\n' for m in masks))
        if projected is not None:
            from verify_twentyone_priority_masks import prefix_masks
            assert set(masks).isdisjoint(prefix_masks(graph,1024))
            graph,edges,marks=(projected/'priority-projected38',projected/'priority-edges38',projected/'priority-projected38.bin')
        result=subprocess.check_output([trace,'21',graph,edges,'--roots',roots,str(workers),'135','179',marks,
                                        '4','--inverse-marks','--forward-minimum'],text=True)
        counts={m:(e,o) for m,e,o in (map(int,s.split()) for s in result.splitlines()[1:])}
        assert sorted(counts)==masks
        for m,mirror in pairs.items():
            assert claims[m][5]==2 and counts[m]==counts[mirror]==tuple(claims[m][6:])
        physical=tuple(map(sum,zip(*(v[:5] for v in claims.values()))))
        debit=sum(e for e,_ in counts.values())
        if projected is None:
            assert physical==(4013637,2337187,326823,56014717,45218198) and debit==112113800
            assert 26283834113709066-debit==26283834001595266
        else:assert physical==(15853872,8658639,1539091,160642291,130710000) and debit==321455578
        print('Forward minimum, verified physical counts',*physical,'even candidates excluded',debit,flush=True)
        return debit


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        exe = work / 'walks'
        build(PROJECT / 'verify_twentyone_root_walks.cpp', exe)
        controls(work, exe)
