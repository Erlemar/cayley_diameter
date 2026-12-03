"""Certify uniform wrapped four-cycle sorting excess bounds for ten increasing runs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_nine_high_defects import orbit_counts
from verify_twentyone_adjacent_layers import PROJECT, build


def singleton_shards():
    path=PROJECT/'ten_run_singleton_ceilings.tsv'
    assert sha256(path.read_bytes()).hexdigest()=='48e387c549999743fbc8110f2f09a77df238ca21cc19cc0dd6f066856c7a4a10'
    rows=[tuple(map(int,line.split())) for line in path.read_text().splitlines()[1:]]
    assert [r[0] for r in rows]==list(range(64)) and all(len(r)==24 for r in rows)
    assert tuple(map(sum,zip(*(r[1:4] for r in rows))))==(309812,341944,341903)
    return [(r[1],r[4:14],r[14:24],r[2:4]) for r in rows]


def ceiling(exe, floor, rectangles, workers, unit_range=None, parts=8):
    def shard(i):
        args=[exe,str(floor),str(i),str(parts)]
        if rectangles:args.append('--rectangles')
        if unit_range is not None:args+=['--two-ended-units',*map(str,unit_range)]
        header,any_donor,unit,*extra=subprocess.check_output(args,text=True).splitlines()
        fields=header.split()
        assert fields[:4]==['10','runs','120288','orders'] and fields[5:]==['colourings','representatives','30477']
        comparison=(0,0)
        if unit_range is not None:
            assert len(extra)==1
            row=extra[0].split();comparison=(int(row[2]),int(row[-1]))
        else:assert not extra
        return int(fields[4]),tuple(map(int,any_donor.split()[2:])),tuple(map(int,unit.split()[2:])),comparison
    with ThreadPoolExecutor(workers) as pool:
        results=list(pool.map(shard,range(parts)))
    assert sum(r[0] for r in results)==309812
    bounds=tuple(tuple(map(max,zip(*(r[i] for r in results)))) for i in (1,2))
    assert all(len(row)==10 for row in bounds)
    comparisons=tuple(map(sum,zip(*(r[3] for r in results))))
    if unit_range==(7,9):
        assert comparisons==(6784,6756)
        assert tuple(row[7:] for row in bounds)==((38,24,24),)*2
    if unit_range==(0,9) and floor==42 and parts==64:
        assert comparisons==(384,384) and bounds==((42,)*10,)*2
    if unit_range==(0,9) and floor==32 and parts==64:
        assert results==singleton_shards()
        assert comparisons==(341944,341903)
        assert bounds==((32,32,32,34,38,38,42,38,32,32),
                        (32,32,32,34,38,38,40,38,32,32))
    print('Ten runs, floor',floor,'rectangle envelopes' if rectangles else 'packet bounds',
          'any donor',bounds[0],'singleton donor',bounds[1],'two-ended comparisons',comparisons,flush=True)
    return bounds


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--floor',type=int,help='also compute a packet ceiling at this threshold')
    parser.add_argument('--high-singletons',action='store_true',help='check the two-ended bounds in the last three columns')
    parser.add_argument('--all-two-ended',action='store_true',help='certify the 42-unit ceiling across all ten columns')
    parser.add_argument('--by-singletons',action='store_true',help='certify the ten individual excess bounds from floor 32')
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    if args.workers<1 or (args.floor is not None and not 0<=args.floor<=150):parser.error('Invalid floor or worker count.')
    orbit_counts(9)
    with TemporaryDirectory() as directory:
        exe=Path(directory)/'ten'
        build(PROJECT/'verify_ten_run_ceiling.cpp',exe)
        assert ceiling(exe,0,True,args.workers)==((46,76,82,88,92,96,100,104,104,104),
                                                  (38,68,74,80,84,88,92,96,100,104))
        if args.floor is not None:
            packet=ceiling(exe,args.floor,False,args.workers)
            if args.floor==50:assert packet==((50,)*10,)*2
        if args.high_singletons:ceiling(exe,24,False,args.workers,(7,9))
        if args.all_two_ended:ceiling(exe,42,False,args.workers,(0,9),64)
        if args.by_singletons:ceiling(exe,32,False,args.workers,(0,9),64)
