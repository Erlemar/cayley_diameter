"""Independent literal verification of the protected-core sorting words.

Test input decoding is shared with an existing affine-code constructor.
Verification uses lifted target comparisons, direct inversion enumeration,
degree/projection checks and the complete word endpoint. It does not use
the protected-core code-update or scheduling helpers.
"""

from itertools import product
from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, '/home/artgor/cayley/theory/diameter/exact_upper_codex')
from affine_code_three_probe import lift_from_code
from protected_core import core_word, multi_core_word, motif_word


def literal_code(w):
    n = len(w)
    periods = (max(w) - min(w)) // n + 2
    out = []
    for i, target in enumerate(w):
        inversions = 0
        for j in range(i + 1, i + periods * n + 1):
            inversions += target > w[j % n] + (j // n) * n
        out.append(inversions)
    return out


def literal_step(w, start, direction):
    n = len(w)
    cells = [start + i for i in range(4)]
    targets = [w[cell % n] + (cell // n) * n for cell in cells]
    if direction == 1:
        change = sum(-1 if targets[0] > target else 1 for target in targets[1:])
        after = targets[1:] + targets[:1]
    else:
        change = sum(-1 if targets[-1] < target else 1 for target in targets[:-1])
        after = targets[-1:] + targets[:-1]
    result = list(w)
    for cell, target in zip(cells, after):
        result[cell % n] = target - (cell // n) * n
    return tuple(result), change


def verify(row):
    w = tuple(row['source'])
    n = len(w)
    assert sorted(target % n for target in w) == list(range(n))
    assert sum(w) == n * (n - 1) // 2
    code = literal_code(w)
    assert code == row['source_code']
    state, length, waste, wrapped = w, sum(code), 0, 0
    for index, ((start, direction), advertised) in enumerate(zip(row['path'], row['changes'])):
        state, change = literal_step(state, start, direction)
        assert change == advertised
        assert change in (-3, -1, 1, 3)
        length += change
        waste += 3 + change
        wrapped += start + 3 >= n
        if index + 1 == row['normalization_moves']:
            actual = literal_code(state)
            assert sum(actual) == length
            assert all(value % 3 == 0 for value in actual)
            assert any([actual[(i + j) % n] for j in range(3)] == [0, 0, 0] for i in range(n))
        if index >= row['normalization_moves']:
            assert direction == 1 and change == -3
    assert len(row['path']) == len(row['changes']) == row['moves']
    assert state == tuple(range(n)) and length == 0
    assert waste == row['waste'] == 3 * row['moves'] - sum(code)
    displacement = [w[i] - i for i in range(n)]
    return dict(n=n, moves=row['moves'], waste=waste, wrapped_moves=wrapped,
                minimum_range=max(displacement) - min(displacement) <= n,
                normalization_moves=row['normalization_moves'])


def rotate(c, shift):
    shift %= len(c)
    return c[-shift:] + c[:-shift] if shift else c[:]


def main():
    rng = random.Random(622326)
    checks, examples = [], []

    # Every terminal ordering, both residues, several loop depths and every cut.
    for n, residue, t, extra_B, extra_C in product((6, 7, 8, 9), (1, 2), range(4), range(3), range(3)):
        R = 3 * t + residue
        c = [3 * (t + 1 + extra_B), 3 * (t + 1 + extra_C), R, 0, 0, 0] + [6] * (n - 6)
        shift = rng.randrange(n)
        row = core_word(lift_from_code(rotate(c, shift)), shift, (shift + 3) % n)
        check = verify(row)
        assert check['waste'] == 2 * residue
        checks.append(dict(kind='one_core', **check))
        if len(examples) < 6:
            examples.append(row)
    print(json.dumps(dict(stage='one_core', checked=len(checks))), flush=True)

    # Arbitrarily many independently sized cores, including zero-length gaps.
    for k in range(1, 9):
        for trial in range(35):
            c, cores = [], []
            for identifier in range(k):
                c.extend(rng.choice((0, 3, 6, 9)) for _ in range(rng.randrange(4)))
                cores.append(len(c))
                residue = rng.choice((1, 2))
                t = rng.randrange(5)
                c.extend((3 * (t + 1 + rng.randrange(3)),
                          3 * (t + 1 + rng.randrange(3)), 3 * t + residue))
            packet = len(c)
            c.extend((0, 0, 0))
            shift = rng.randrange(len(c))
            shifted_cores = [(start + shift) % len(c) for start in cores]
            row = multi_core_word(lift_from_code(rotate(c, shift)), shifted_cores, (packet + shift) % len(c))
            check = verify(row)
            assert check['waste'] == 2 * sum(c[start + 2] % 3 for start in cores)
            checks.append(dict(kind='many_cores', **check))
            if k in (3, 8) and trial == 0:
                examples.append(row)
    print(json.dumps(dict(stage='many_cores', checked=len(checks))), flush=True)

    # All small height orderings of the generic motif, including nonminimum sources.
    for A in (3, 6, 9, 12, 15):
        for B, C in product(range(A, 19, 3), repeat=2):
            n = rng.choice((6, 7, 8, 9, 12, 15))
            c = [0, A, 0, B, C, 0] + [rng.choice((0, 3, 6, 9)) for _ in range(n - 6)]
            shift = rng.randrange(n)
            row = motif_word(lift_from_code(rotate(c, shift)), shift)
            check = verify(row)
            assert check['waste'] == 6
            checks.append(dict(kind='motif', **check))
    print(json.dumps(dict(stage='motif', checked=len(checks))), flush=True)

    # Minimum binary instances in the dense regime: z=M+r, q=M*r.
    for M in range(3, 25, 3):
        for r, p in product((1, 2, 3), (max(3, M - 3), M, M + 3)):
            z = M + r
            c = [0, M, 0, M, M, 0] + [0] * (z - 3) + [M] * (p - 3)
            tail = c[6:]
            rng.shuffle(tail)
            c[6:] = tail
            shift = rng.randrange(len(c))
            row = motif_word(lift_from_code(rotate(c, shift)), shift)
            check = verify(row)
            assert check['minimum_range']
            n = len(c)
            D = (n * n // 4 + 4) // 3
            if n == 9 or n >= 11:
                assert check['moves'] <= D
            checks.append(dict(kind='minimum_binary', **check))
            if M in (6, 18) and r == 1 and p == M:
                examples.append(row)

    # Long mixed states exercise packet/cores wrapping many times.
    for n in (60, 90, 120):
        for trial in range(4):
            k = 5 + trial
            c, cores = [], []
            for i in range(k):
                c.extend(rng.choice((0, 3, 6)) for _ in range(2))
                cores.append(len(c))
                t, residue = rng.randrange(6), rng.choice((1, 2))
                c.extend((3 * (t + 2), 3 * (t + 3), 3 * t + residue))
            c.extend(rng.choice((0, 3, 6, 9)) for _ in range(n - len(c) - 3))
            packet = len(c)
            c.extend((0, 0, 0))
            row = multi_core_word(lift_from_code(c), cores, packet)
            checks.append(dict(kind='long_many_cores', **verify(row)))
    report = dict(complete=True, checked=len(checks), checks=checks,
                  counts={kind:sum(check['kind'] == kind for check in checks)
                          for kind in sorted({check['kind'] for check in checks})},
                  moves=sum(check['moves'] for check in checks),
                  wrapped_moves=sum(check['wrapped_moves'] for check in checks),
                  minimum_sources=sum(check['minimum_range'] for check in checks),
                  constructor_sha256=hashlib.sha256((ROOT / 'protected_core.py').read_bytes()).hexdigest(),
                  verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  scope='literal checks of the proved conditional core and motif theorems; no all-input closure')
    (ROOT / 'protected_core_verification.json').write_text(json.dumps(report, indent=2) + '\n')
    (ROOT / 'protected_core_examples.json').write_text(json.dumps(examples, indent=2) + '\n')
    print(json.dumps({key:report[key] for key in ('complete', 'checked', 'counts', 'moves',
                                                'wrapped_moves', 'minimum_sources')}), flush=True)


if __name__ == '__main__':
    main()
