"""Rebuild both signed marked-window graphs after rank and site four-turn tests."""
from argparse import ArgumentParser
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_rank_turn_counts import build
from verify_twentyone_tight_rings import DATA, digest


LOWER_MARKS = '7e0149ea95d56d4d7cae73c98ef33f7c0e5e0d9d95a17973ab295f0d182271ba'
EXPECTED = {
    'priority-projected37': '5eac3dcaf0fe0652b01eb4e5462a0cd77cd4d841313c54f16d25e9345a6ef939',
    'priority-projected37.bin': 'cf91649c012be00f313e1a3d2e0da2622eed7c8fe7082371cb0af1ff62c5e32c',
    'priority-edges37': '0f19e060e39d9a3a1a6068a5a418260668ba593ccca76d1c7d49a589e09ad4a9',
    'priority-projected38': 'b44a1b51ab4c4c213d7f7f9f7d43848dd0d89719dfb31847fe0a85253300d2b4',
    'priority-projected38.bin': 'c291bfeab70dda3097b983c2c6f7b83c58020d7ef15f6547f84398c2b2a7f81b',
    'priority-edges38': '6395f7030be365b81da38d50ed0e90c7cd041a7dd3a9c4f70d07ffdb13349a51',
}


def rebuild(program, close, source, lower, output, work):
    assert digest(lower) == LOWER_MARKS
    for name, value in DATA.items():
        assert digest(source/name) == value, name
    for cap, before, after in ((37, 684627288, 683632396), (38, 184759869, 184155909)):
        graph = source/f'priority-projected{cap}'
        edges = source/f'priority-edges{cap}'
        relation = graph.with_suffix('.bin')
        filtered = work/'filtered.bin'
        closed = work/'closed.bin'
        reference = lower if cap == 37 else output/'priority-projected37.bin'
        extra = [] if cap == 37 else [output/'priority-projected37', reference]
        # For comparison also recover the original-relation 19-test count at cap 38.
        if cap == 38:
            report = subprocess.check_output([program, '--filter', source/'priority-projected37.bin',
                                              relation, filtered], text=True).strip()
            assert report.endswith('tuples 184759869 184156655')
            print(report, flush=True)
        report = subprocess.check_output([program, '--filter', reference, relation, filtered],
                                         text=True).strip()
        assert report.endswith(f'tuples {before} {after}')
        print(report, flush=True)
        subprocess.run([close, '--refine-marks', '21', graph, filtered, edges, closed, *extra], check=True)
        subprocess.run([close, '--project', '21', graph, closed, output/graph.name,
                        output/edges.name, output/relation.name], check=True)
    for name, value in EXPECTED.items():
        assert digest(output/name) == value, name


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--graphs', type=Path)
    parser.add_argument('--lower36-marks', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if any((args.graphs, args.lower36_marks, args.output)) and not all((args.graphs, args.lower36_marks, args.output)):
        parser.error('For graph reconstruction, supply all three paths.')
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        if args.output.resolve() == args.graphs.resolve() or any((args.output/name).exists() for name in EXPECTED):
            parser.error('Select a fresh output directory for the six graph files.')
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        program = build(work, 'verify_twentyone_rank_turn_marks')
        control = subprocess.check_output([program, '--controls'], text=True).strip()
        assert control == 'Seven-site complete labeled boards 5040 masks only 2264 marked 202'
        print(control, flush=True)
        if args.output:
            close = build(work, 'verify_twentyone_four_site_descent')
            rebuild(program, close, args.graphs, args.lower36_marks, args.output, work)
