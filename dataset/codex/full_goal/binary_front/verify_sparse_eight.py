"""Independent literal checks of the minimum-gap-eight routing theorem."""

from itertools import permutations, product
from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
from sparse_eight import certificate
from verify_protected_core import literal_code, literal_step


def derangements(m):
    return (tau for tau in permutations(range(m)) if all(i != tau[i] for i in range(m)))


def random_derangement(m, rng):
    while True:
        tau = list(range(m))
        rng.shuffle(tau)
        if all(i != tau[i] for i in range(m)):
            return tuple(tau)


def aligned(n):
    return [b for b in range(3, n, 3) if abs(n - 2 * b) <= 3]


def verify(row):
    tau, gaps, b = row['tau'], row['gaps'], row['b']
    m, n = len(tau), len(row['source'])
    points = [0]
    for gap in gaps[:-1]:
        points.append(points[-1] + gap + 1)
    sigma = list(range(n))
    for i, point in enumerate(points):
        sigma[point] = points[tau[i]]
    source = tuple(row['source'])
    assert [target % n for target in source] == [(value + b) % n for value in sigma]
    assert sum(source) == n * (n - 1) // 2
    displacement = [source[i] - i for i in range(n)]
    assert max(displacement) - min(displacement) <= n
    code = literal_code(source)
    assert code == row['source_code']
    A = sum(tau[i] > i for i in range(m))
    ordinal = tuple(tau[i] + A - m * (tau[i] > i) for i in range(m))
    q = A * (m - A) - sum(literal_code(ordinal))
    assert q == row['q'] and sum(code) == b * (n - b) - q
    assert sum(string.count('L') for string in row['strings']) == b - A
    state, length, waste, wrapped = source, sum(code), 0, 0
    sink_without_local_L = sum(not row['strings'][sink].startswith('LLLL')
                               for sink, residue in row['sinks'].items() if residue == 1)
    for index, ((start, direction), advertised) in enumerate(zip(row['path'], row['changes'])):
        state, change = literal_step(state, start, direction)
        assert change == advertised
        length += change
        waste += 3 + change
        wrapped += start + 3 >= n
        if index < row['block_moves']:
            assert change == -3
        if index + 1 == row['block_moves']:
            actual = literal_code(state)
            assert sum(actual) == length
            for sink, residue in row['sinks'].items():
                point = points[sink]
                assert actual[(point - 2) % n] == actual[(point - 1) % n] == b
                assert actual[point] % 3 == residue and actual[point] <= b
    assert state == tuple(range(n)) and length == 0
    assert len(row['path']) == len(row['changes']) == row['moves']
    assert waste == row['waste'] == 2 * sum(row['sinks'].values())
    assert waste <= q + 3
    D = (n * n // 4 + 4) // 3
    assert row['D'] == D and row['moves'] <= D
    return dict(n=n, m=m, cycles=sum(1 for _ in cycles(tau)), b=b,
                blocks=len(row['chosen']), sinks=len(row['sinks']),
                moves=row['moves'], waste=waste, minimum_gap=min(gaps),
                wrapped_moves=wrapped, residue_one_sinks_without_four_L=sink_without_local_L)


def cycles(tau):
    seen = set()
    for start in range(len(tau)):
        if start in seen:
            continue
        members, at = [], start
        while at not in seen:
            seen.add(at)
            members.append(at)
            at = tau[at]
        assert at == start
        yield members


def main():
    rng = random.Random(808801)
    here = Path(__file__).resolve().parent
    checks, examples = [], []
    for m in range(2, 7):
        patterns = [(8,) * m, (9,) * m, (10,) * m,
                    tuple(8 + i % 3 for i in range(m)),
                    tuple(8 if i % 2 else 11 for i in range(m)),
                    (8 + 3 * m,) + (8,) * (m - 1)]
        for tau in derangements(m):
            for gaps in patterns:
                n = m + sum(gaps)
                for b in aligned(n):
                    for cut in range(m):
                        row = certificate(tau, b, gaps, cut)
                        checks.append(dict(kind='all_small_derangements', **verify(row)))
                        if len(examples) < 4 and row['sinks']:
                            examples.append(row)
        print(json.dumps(dict(stage='small', m=m, checked=len(checks))), flush=True)

    # Every residue profile at m<=4, with nonuniform minimum-eight gaps.
    for m in range(2, 5):
        for gaps in product((8, 9, 10), repeat=m):
            n = m + sum(gaps)
            for tau in derangements(m):
                for b in aligned(n):
                    row = certificate(tau, b, gaps, cut=rng.randrange(m))
                    checks.append(dict(kind='all_small_gap_residues', **verify(row)))
    print(json.dumps(dict(stage='all_small_gap_residues', checked=len(checks))), flush=True)

    # The old gap-nine failure of sink space, reduced to exact gap eight.
    tau = (1, 0, 5, 4, 3, 2, 8, 6, 7, 12, 11, 10, 9, 14, 13, 16, 15)
    gaps = (8,) * len(tau)
    for b in aligned(len(tau) + sum(gaps)):
        for cut in range(len(tau)):
            row = certificate(tau, b, gaps, cut)
            checks.append(dict(kind='old_sink_space_failure', **verify(row)))
            if cut == 0:
                examples.append(row)

    # Arbitrary m/cycle structure at exact gap eight and mixed gaps.
    for m in (8, 12, 20, 40):
        for trial in range(20):
            tau = random_derangement(m, rng)
            gaps = [8 if trial % 2 == 0 else rng.choice((8, 9, 10, 12)) for _ in range(m)]
            n = m + sum(gaps)
            for b in aligned(n):
                row = certificate(tau, b, gaps, cut=rng.randrange(m))
                checks.append(dict(kind='large_arbitrary', **verify(row)))
    print(json.dumps(dict(stage='large_arbitrary', checked=len(checks))), flush=True)

    # Tight supply sides, including offsets far from the centre.
    for m in (4, 6, 8, 12, 20):
        for trial in range(10):
            tau = random_derangement(m, rng)
            k = sum(1 for _ in cycles(tau))
            gaps = [8] * m
            gaps[0] += 6 * m
            n = m + sum(gaps)
            b = 3 * ((3 * m + 2 * k + 2) // 3)
            row = certificate(tau, b, gaps, cut=rng.randrange(m))
            checks.append(dict(kind='tight_L_supply', **verify(row)))
            a = 3 * m + k
            gaps[0] += (-(n - a)) % 3
            n = m + sum(gaps)
            row = certificate(tau, n - a, gaps, cut=rng.randrange(m))
            checks.append(dict(kind='tight_R_supply', **verify(row)))
    report = dict(complete=True, checked=len(checks), checks=checks,
                  counts={kind:sum(check['kind'] == kind for check in checks)
                          for kind in sorted({check['kind'] for check in checks})},
                  moves=sum(check['moves'] for check in checks),
                  wrapped_moves=sum(check['wrapped_moves'] for check in checks),
                  maximum_n=max(check['n'] for check in checks),
                  residue_one_sinks_without_four_L=sum(check['residue_one_sinks_without_four_L'] for check in checks),
                  constructor_sha256=hashlib.sha256((here / 'sparse_eight.py').read_bytes()).hexdigest(),
                  core_constructor_sha256=hashlib.sha256((here / 'protected_core.py').read_bytes()).hexdigest(),
                  verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  scope='general minimum-gap-eight theorem; full diameter goal remains open')
    (here / 'sparse_eight_verification.json').write_text(json.dumps(report, indent=2) + '\n')
    (here / 'sparse_eight_examples.json').write_text(json.dumps(examples, indent=2) + '\n')
    print(json.dumps({key:report[key] for key in ('complete', 'checked', 'counts', 'moves', 'wrapped_moves',
                                                'maximum_n', 'residue_one_sinks_without_four_L')}), flush=True)


if __name__ == '__main__':
    main()
