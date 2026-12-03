"""Reproduce complete high circular adjacent-distance layers on the labeled 21-cycle."""

import argparse
from hashlib import sha256
from math import comb
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from verify_twentyone_adjacent_layers import (BASE_ARCHIVE, BASE_SHA, PROJECT, SOURCE_ARCHIVE,
    SOURCE_SHA, build, noninvolution_counts, support_orbits)
from wrapped4_layers import layer_counts, packed_offset_layers


def claims():
    records = {}
    for line in (PROJECT/'twentyone_high_layer_counts.txt').read_text().splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        layer, width, m, q, *data = map(int, line.split())
        assert layer == width*(21-width)-q and (layer, width, m) not in records
        orders, supports, tested, window, neighbor, physical = data
        assert orders*supports == tested == window+neighbor+physical
        records[layer, width, m] = (q, *data)
    layers = {d for d, _, _ in records}
    assert layers and layers == set(range(min(layers), 103)) and min(layers) >= 100
    expected = set()
    for layer in layers:
        for width in range(11):
            q = width*(21-width)-layer
            if q <= 5:
                continue
            cores = noninvolution_counts(q)
            for m in range(7, 2*q):
                key = layer, width, m
                expected.add(key)
                # Each reflection of the odd polygon fixes one site and ten pairs.
                numerator = support_orbits(21, m)+comb(10, m//2)
                assert numerator % 2 == 0
                assert records[key][:3] == (q, cores[m], numerator//2)
    assert set(records) == expected
    counts = layer_counts(21, 110-min(layers))
    independent = [0]*len(counts)
    for _, delta, row in packed_offset_layers(21, len(counts)-1):
        for q, count in enumerate(row):
            independent[delta+q] += count
    assert counts == independent
    for d in sorted(layers, reverse=True):
        rows = [row for (layer, _, _), row in records.items() if layer == d]
        print('Adjacent distance', d, 'labeled boards', counts[110-d],
              'representatives', sum(row[3] for row in rows),
              'terminal charts', sum(row[-1] for row in rows), flush=True)
    print('Labeled boards in all covered top layers', sum(counts), flush=True)
    return records


def replay(tables, selected, sample):
    tables = tables.resolve()
    if any(not (tables/f'w4_packet_radius_{i}.bin').is_file() for i in range(7)):
        raise SystemExit('The seven twelve-site w4_packet_radius_OFFSET.bin tables are required.')
    for name, digest in ((SOURCE_ARCHIVE, SOURCE_SHA), (BASE_ARCHIVE, BASE_SHA)):
        assert sha256((PROJECT/name).read_bytes()).hexdigest() == digest
    caps = {38-layer%2 for layer, _, _ in selected}
    environment = dict(os.environ, WRAPPED4_TABLES=str(tables))
    with TemporaryDirectory() as temp:
        work = Path(temp)
        with ZipFile(PROJECT/SOURCE_ARCHIVE) as source, ZipFile(PROJECT/BASE_ARCHIVE) as base:
            for cap in sorted(caps):
                (base if cap % 2 else source).extract(f'fourcut-masks-10-{cap%2}.bin', work)
                source.extract(f'fourcut-layer-{cap}.bin', work)
            for name in ('signed-root-counts.cpp', 'signed-hall-terminal.cpp', 'shortened_grid_profiles.txt'):
                source.extract(name, work)
        build(work/'signed-root-counts.cpp', work/'graphs')
        subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17', '-pthread',
            '-I'+str(PROJECT), str(PROJECT/'verify_twentyone_high_layers.cpp'),
            str(work/'signed-hall-terminal.cpp'), '-o', str(work/'layers')], check=True)
        for cap in sorted(caps):
            subprocess.run([str(work/'graphs'), str(work), str(cap), str(work/f'graph{cap}'),
                            str(work/'roots')], check=True)
        for (layer, width, m), (q, orders, supports, tested, window, neighbor, physical) in selected.items():
            cap = 38-layer%2
            nshards = 251 if sample else 1
            result = subprocess.check_output([str(work/'layers'), str(work/f'graph{cap}'), str(m),
                str(q), str(width), '0', str(nshards)], cwd=work, env=environment, text=True,
                stderr=subprocess.DEVNULL)
            # The line BFS emits two integer columns per distance layer before the census.
            lines = [tuple(map(int, line.split())) for line in result.splitlines()]
            assert lines and all(len(row) == 2 for row in lines[:-1]) and len(lines[-1]) == 12
            output = lines[-1]
            assert output[:7] == (q, width, m, 0, nshards, orders, supports)
            visited, *filters = output[7:]
            assert len(filters) == 4 and filters[-1] == 0
            assert sum(filters) == visited == orders*((supports+nshards-1)//nshards)
            if not sample:
                assert output[7:] == (tested, window, neighbor, physical, 0)
            print('Replayed', layer, 'width', width, 'moving sites', m,
                  'representatives', visited, 'terminal charts', filters[2], flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', type=Path, metavar='TABLE_DIRECTORY')
    parser.add_argument('--sample', action='store_true', help='replay one of 251 support shards')
    parser.add_argument('--adjacent', type=int)
    parser.add_argument('--width', type=int)
    parser.add_argument('--moved', type=int)
    args = parser.parse_args()
    records = claims()
    if args.replay:
        chosen = {k: v for k, v in sorted(records.items(), reverse=True)
                  if all(condition is None or condition == k[i]
                         for i, condition in enumerate((args.adjacent, args.width, args.moved)))}
        if not chosen:
            parser.error('No completed case matches these choices.')
        replay(args.replay, chosen, args.sample)
