"""Audit Claude's odd 21-site placement receipts and the 256 long-gap shards at difference six."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tarfile
from tempfile import TemporaryDirectory

from verify_tight_ring_middle_two_marks import first_stage, second_stage
from verify_twentyone_four_and_triple import PILOTS, representatives
from verify_twentyone_rank_turn_counts import build
from wrapped4_general import minimum_lift, outgoing_counts


HERE = Path(__file__).resolve().parent
ODD = 'CLAUDE_four_plus_triple_8_9_10_7.tar.xz'
SIX = 'CLAUDE_difference_six_long.tar.xz'
TOTALS = {
    7: (57, 737208864000, 17865, 1035462818, 0, 0),
    8: (63, 1727261625600, 47086, 120292576, 0, 0),
    9: (64, 2501335468800, 71221, 383028367, 30, 0),
    10: (50, 2085652800000, 58270, 317765590, 77, 0),
}


def odd_receipts():
    file = HERE/ODD
    assert sha256(file.read_bytes()).hexdigest() == '6545909118bfedc555b9b3c58cf81d0f67763ee08e01fe9f058cad9f7a2bf08b'
    groups = defaultdict(dict)
    with tarfile.open(file) as archive:
        for item in archive:
            name = Path(item.name)
            if not name.name.startswith('placement-'):
                continue
            key = tuple(map(int, name.stem.split('-')[1:]))
            rows = archive.extractfile(item).read().decode().splitlines()
            assert len(rows) == 1 and key not in groups[key[0]]
            fields = rows[0].split()
            assert fields[:2] == ['Pair', '37'] and tuple(map(int, fields[2:5])) == key
            assert fields[5::2] == ['raw', 'masks', 'visits', 'terminals', 'open']
            stats = tuple(map(int, fields[6::2]))
            assert min(stats) >= 0 and stats[4] == 0 and stats[3] <= stats[2]
            groups[key[0]][key] = stats
    all_keys = representatives(37, 4, 3)
    for d, rows in sorted(groups.items()):
        keys = {key for key in all_keys if key[0] == d}
        if d == 7:
            keys -= PILOTS.keys()
        assert rows.keys() <= keys
        if d in (8, 9):
            assert rows.keys() == keys
        total = (len(rows), *map(sum, zip(*rows.values())))
        assert total == TOTALS[d]
        print('Four displacement', d, 'receipts out of', len(keys), 'counts', *total, flush=True)
    assert groups.keys() == TOTALS.keys()
    with TemporaryDirectory() as tmp:
        program = build(Path(tmp), 'verify_twentyone_join_profiles')
        lines = subprocess.check_output([program, '--profiles'], text=True).splitlines()
    profiles = [l.split() for l in lines if l.startswith('Profile ')]
    assert len(profiles) == 782
    any_runs = twelve = 0
    for fields in profiles:
        widths = tuple(map(int, fields[1:-4]))
        if max(widths) == 4 and widths.count(4) == widths.count(3) == 1:
            odd = int(fields[-1])
            any_runs += odd
            if len(widths) >= 12:
                twelve += odd
    assert (any_runs, twelve) == (3174596740544166, 3174254243865306)
    assert any_runs%21 == twelve%21 == 0
    print('Four at one of the four displacements, one separate maximal triple, odd boards',
          4*(any_runs//21), 'with at least twelve runs', 4*(twelve//21), flush=True)
    witness = [(i+9)%21 for i in range(21)]
    witness[19], witness[20] = witness[20], witness[19]
    assert all(witness[i] == (i+9)%21 for i in range(7))
    assert sum(outgoing_counts(minimum_lift(witness))) == 107
    print('Attaining odd board, adjacent distance 107 and four-turn distance 37', *witness, flush=True)
    return groups


def audit_six(rebuild):
    file = HERE/SIX
    assert sha256(file.read_bytes()).hexdigest() == '683882c30c0b232a5eaf40f640515af540f073568d0d8476c7399b1eb321525e'
    parents = [p for p in first_stage(6) if min(p[0][4:6]) >= 6]
    assert len(parents) == 3599
    total = residual = 0
    with tarfile.open(file) as archive:
        def read(name):
            return archive.extractfile(name).read().decode()
        for i in range(256):
            subset = parents[i::256]
            lines = read(f'logs/six-{i}.out').splitlines()
            assert read(f'logs/six-{i}.err') == ''
            tag = lines[-1].split()
            assert tag[:5] == ['Long','shard',str(i),'of','256'] and tag[5::2] == ['parents','refinements','remaining']
            n, tested, opened = map(int, tag[6::2])
            rows = [(tuple(r), tuple(map(tuple, ends))) for r, ends in
                    map(json.loads, read(f'shards/six-{i}.jsonl').splitlines())]
            assert (n, opened) == (len(subset), len(rows)) and len(set(rows)) == len(rows)
            owners = {(r, tuple(v[:1] if j%2 == 0 else v[-1:] for j,v in enumerate(ends))) for r,ends in rows}
            assert owners <= set(subset)
            if rebuild:
                count, generated = second_stage(subset, 6)
                assert (tested, rows) == (count, generated)
            total += tested
            residual += opened
    assert (total, residual) == (273671, 2713)
    print('Difference six, shards, parents, second-width refinements, remaining', 256, len(parents),
          total, residual, 'regenerated' if rebuild else 'authenticated', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild-six', action='store_true')
    args = parser.parse_args()
    odd_receipts()
    audit_six(args.rebuild_six)
