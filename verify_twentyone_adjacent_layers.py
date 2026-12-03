"""Reproduce the top two new 21-site layers for the wrapped four-cycle bound."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import permutations
from math import comb, gcd
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from wrapped4_layers import arc_steps, layer_counts

PROJECT = Path(__file__).resolve().parent
SOURCE_ARCHIVE = 'twentyone_two_ended_sources.zip'
SOURCE_SHA = 'c5c203be0e5cb201ec366944207be51f3930b36072305e07e4e028e34caf9b59'
BASE_ARCHIVE = 'twentyone_root_progress.zip'
BASE_SHA = '0350d9a50d6749005f45e6a50b3a969de912644098c0e9333a2a6f119e05969d'


def support_orbits(n, moved):
    total = 0
    for shift in range(n):
        cycles = gcd(n, shift)
        period = n//cycles
        if moved % period == 0:
            total += comb(cycles, moved//period)
    assert total % n == 0
    return total//n


def noninvolution_counts(defect):
    """Subtract exact reciprocal patterns from all directed arc histories."""
    def crossing_distribution(pairs):
        # Matchings close one chord at a time. Passing j open chords adds j crossings.
        paths = Counter({(0, 0): 1})
        for _ in range(2*pairs):
            updated = Counter()
            for (height, crossings), count in paths.items():
                updated[height+1, crossings] += count
                for j in range(min(height, (defect-pairs)//2-crossings+1)):
                    updated[height-1, crossings+j] += count
            paths = updated
        return paths

    counts = {}
    states = Counter({(0, 0, 0): 1})
    for moved in range(2*defect+1):
        total = sum(v for (h, _, q), v in states.items() if h == 0 and q == defect)
        pairs = moved//2
        if moved % 2 == 0 and (defect-pairs) % 2 == 0:
            total -= crossing_distribution(pairs)[0, (defect-pairs)//2]
        counts[moved] = total
        states = arc_steps(states, defect)
    return counts


def literal_cores(moved, defect):
    count = 0
    for p in permutations(range(moved)):
        if any(i == v for i, v in enumerate(p)) or all(p[v] == i for i, v in enumerate(p)):
            continue
        q = sum(abs(i-v) for i, v in enumerate(p))
        q -= sum(a > b for i, a in enumerate(p) for b in p[i+1:])
        count += (q == defect)
    return count


def read_claims():
    claims = {}
    data = PROJECT/'twentyone_adjacent_layer_counts.txt'
    for line in data.read_text().splitlines():
        if line.startswith('#') or not line.strip():
            continue
        q, m, *values = map(int, line.split())
        assert (q, m) not in claims and len(values) == 12
        cores, supports, tested, initial, second, neighbor, residual, *physical = values
        assert tested == cores*supports == initial+second+neighbor+residual
        assert len(physical) == 5 and sum(physical) == residual
        claims[q, m] = tuple(values)
    return claims


def check_counts(claims):
    sizes = layer_counts(21, 7)
    assert sizes == [2, 420, 29262, 1021860, 21611170, 309539412, 3236076620, 26064631416]
    assert set(claims) == {(q, m) for q in (6, 7) for m in range(7, 2*q)}
    for q in (6, 7):
        counts = noninvolution_counts(q)
        assert counts[2*q] == 0 and literal_cores(7, q) == counts[7]
        for m in range(7, 2*q):
            assert (counts[m], support_orbits(21, m)) == claims[q, m][:2]
        print('Adjacent distance', 110-q, 'labeled boards', sizes[q],
              'tested support and order representatives', sum(claims[q,m][2] for m in range(7,2*q)),
              flush=True)
    print('Labeled boards in all covered adjacent layers', sum(sizes), flush=True)


def build(source, executable):
    subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17', '-pthread',
                    str(source), '-o', str(executable)], check=True)


def replay(tables, selected, claims, sample):
    tables = tables.resolve()
    if any(not (tables/f'w4_packet_radius_{i}.bin').is_file() for i in range(7)):
        raise SystemExit('The replay needs all seven w4_packet_radius_OFFSET.bin tables.')
    for name, digest in ((SOURCE_ARCHIVE, SOURCE_SHA), (BASE_ARCHIVE, BASE_SHA)):
        assert sha256((PROJECT/name).read_bytes()).hexdigest() == digest
    with TemporaryDirectory() as temporary:
        work = Path(temporary)
        with ZipFile(PROJECT/SOURCE_ARCHIVE) as sources, ZipFile(PROJECT/BASE_ARCHIVE) as base:
            base.extract('fourcut-masks-10-1.bin', work)
            for name in ('fourcut-masks-10-0.bin', 'sharp-37.tsv', 'shortened_grid_profiles.txt',
                         *(f'fourcut-layer-{b}.bin' for b in (36, 37, 38))):
                sources.extract(name, work)
            # The archive's CLI guard originally exposed budgets 37 through 39.
            # The mask, endpoint and canonical ordering algorithms also apply at 36.
            source = sources.read('signed-root-counts.cpp').decode()
            assert source.count('cap<37||cap>39') == 1
            (work/'graph.cpp').write_text(source.replace('cap<37||cap>39', 'cap<36||cap>39'))
        build(work/'graph.cpp', work/'graphs')
        build(PROJECT/'verify_twentyone_adjacent_layers.cpp', work/'layers')
        build(PROJECT/'verify_twentyone_walk_terminals.cpp', work/'terminal')
        budgets = {38-q%2-i for q, _ in selected for i in (0, 1)}
        for cap in sorted(budgets):
            subprocess.run([str(work/'graphs'), str(work), str(cap), str(work/f'graph{cap}'),
                            str(work/'roots')], check=True)
        for q, m in selected:
            cap = 38-q%2
            shards = 251 if sample else 1
            rows = work/'residual.tsv'
            report = subprocess.check_output([str(work/'layers'), str(work/f'graph{cap}'),
                str(work/f'graph{cap-1}'), str(m), '0', str(shards), str(rows), str(q),
                str(work/'sharp-37.tsv')], text=True)
            size, part, total, cores, supports, tested, *filters = map(int, report.split())
            assert (size, part, total) == (m, 0, shards) and (cores, supports) == claims[q,m][:2]
            assert tested == cores*((supports+shards-1)//shards) == sum(filters)
            if not sample:
                assert (cores, supports, tested, *filters) == claims[q,m][:7]
            tally = [0]*6
            if filters[-1]:
                # Add the support-size key expected by the public physical checker.
                log = work/'terminal.log'
                with log.open('w') as output, rows.open('rb') as source, subprocess.Popen(
                    [str(work/'terminal'), str(work/'shortened_grid_profiles.txt'), str(tables), str(cap)],
                    stdin=subprocess.PIPE, stdout=output, stderr=output) as proc:
                    tag = f'{m} '.encode()
                    for chunk in iter(lambda: source.readlines(1<<20), []):
                        proc.stdin.writelines(tag+line for line in chunk)
                    proc.stdin.close()
                    if proc.wait() != 0:
                        raise RuntimeError('An unresolved labeled board occurred: '+log.read_text()[-2000:])
                reports = [line.split() for line in log.read_text().splitlines() if line.startswith('Root ')]
                assert len(reports) == 1 and int(reports[0][1]) == m
                tally = list(map(int, reports[0][2:]))
            assert len(tally) == 6 and tally[-1] == 0 and sum(tally) == filters[-1]
            if not sample:
                assert tuple(tally[:-1]) == claims[q,m][7:]
            print('Replayed defect', q, 'support', m, 'representatives', tested,
                  'physical checks', sum(tally), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with Python assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', type=Path, metavar='TABLE_DIRECTORY')
    parser.add_argument('--sample', action='store_true', help='first of 251 support shards per size')
    parser.add_argument('--defect', type=int, choices=(6,7))
    parser.add_argument('--moved', type=int, help='restrict physical replay to this support size')
    args = parser.parse_args()
    ledger = read_claims()
    check_counts(ledger)
    if args.replay:
        chosen = [(q,m) for q,m in sorted(ledger)
                  if args.defect in (None,q) and args.moved in (None,m)]
        if not chosen:
            parser.error('The selected support size is outside the finite search.')
        replay(args.replay, chosen, ledger, args.sample)
