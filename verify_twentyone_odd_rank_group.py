"""Reproduce the refined four-omission bound over every odd 21-site origin."""
from argparse import ArgumentParser
from gzip import decompress
from hashlib import sha256
from math import factorial
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_rank_turn_closure import EXPECTED
from verify_twentyone_rank_turn_counts import HERE, LOWER_SHA, build, check_ledger
from verify_twentyone_rank_turn_group import mirror
from verify_twentyone_tight_rings import digest


def ledger():
    data = decompress((HERE/'twentyone_odd_rank_neighbor_origins.tsv.gz').read_bytes())
    assert sha256(data).hexdigest() == '435d4d555d162977cfa21646d2be93d2f32f5a09c3cbbc59d9453c9b4ba1bfb5'
    title, *lines = data.decode('ascii').splitlines()
    assert title == 'mask\teven\todd'
    rows = {}
    for line in lines:
        m, even, odd = map(int, line.split())
        assert 0 <= m < 2**21 and m.bit_count() == 10 and m <= mirror(m) and m not in rows
        assert 0 <= min(even,odd) <= max(even,odd) <= factorial(10)*factorial(11)//2
        rows[m] = even, odd
    assert len(rows) == 77160 and sum(m == mirror(m) for m in rows) == 116
    deep = {m: v[-1] for (cap,_), by_mask in check_ledger().items() if cap == 37
            for m,v in by_mask.items()}
    assert len(deep) == 128 and all(min(m,mirror(m)) in rows and deep[m] == deep[mirror(m)] for m in deep)
    subtotal = bound = improved = 0
    for m, (_, odd) in rows.items():
        weight = 1 + (m != mirror(m))
        subtotal += weight*odd
        best = min(odd,deep.get(m,odd))
        bound += weight*best
        improved += weight*(best < odd)
    assert (subtotal,bound,improved) == (507965454759030097,507899502217158921,128)
    # The even bound is equation (1002), checked by verify_twentyone_rank_turn_group.py.
    covered = factorial(21) - bound - 23841954010177432
    assert covered == 50559200715482103647
    print('Odd upper from all 154204 masks', subtotal, 'after deeper counts', bound,
          'whole-group lower coverage', covered, flush=True)
    return rows


def replay(graphs, lower, rows, workers, sample):
    for name, value in EXPECTED.items():
        assert digest(graphs/name) == value
    assert digest(lower) == LOWER_SHA
    graph = graphs/'priority-projected37'
    live = {int(f[0]) for line in graph.read_text().splitlines() if int((f:=line.split())[2])}
    assert len(live) == 154204 and live == {k for m in rows for k in (m,mirror(m))}
    keys = sorted(rows)
    if sample:
        different = next(m for m in keys if m != mirror(m))
        keys = [different,mirror(different),next(m for m in keys if m == mirror(m))]
    with TemporaryDirectory() as d:
        work = Path(d)
        trace = build(work,'verify_twentyone_consecutive_trace')
        for start in range(0,len(keys),8192):
            subset = keys[start:start+8192]
            roots = work/'origins'
            roots.write_text(''.join(f'{x}\n' for x in subset))
            command = [trace,'21',graph,graphs/'priority-edges37','--origin-masks',roots,
                       str(workers),'124','183',graph.with_suffix('.bin'),'4',
                       '--inverse-marks','--rank-neighbor-masks',lower]
            title, *lines = subprocess.check_output(command,text=True).splitlines()
            assert title == 'Distinct consecutive omissions 11529713 excluded 77588 remembered edge counts 85120'
            actual = [tuple(map(int,line.split())) for line in lines]
            assert len(actual) == len(subset) and {m for m,_,_ in actual} == set(subset)
            assert all((e,o) == rows[min(m,mirror(m))] for m,e,o in actual)
            print('Replayed',start+len(subset),'of',len(keys),'origin masks',flush=True)


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('--refined',type=Path)
    p.add_argument('--lower36',type=Path)
    p.add_argument('--sample',action='store_true')
    p.add_argument('--workers',type=int,default=3)
    a = p.parse_args()
    if not __debug__ or bool(a.refined) != bool(a.lower36) or (a.sample and not a.refined) or a.workers < 1:
        p.error('Use enabled assertions, both graph inputs for replay, and a positive worker count.')
    counts = ledger()
    if a.refined:
        replay(a.refined.resolve(),a.lower36.resolve(),counts,a.workers,a.sample)
