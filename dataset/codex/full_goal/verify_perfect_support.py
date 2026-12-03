"""Literal affine replay, separate from the constructors' code updates."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import random
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'zero_corridor_review'))
from perfect_support import perfect_two_gap_clipping, uniform_blocks_word, lift_from_code
from verify_zero_corridor import literal_code
from verify_r2_core_extension import jump


def main():
    rng = random.Random(2026112061)
    counts = {'two_gap_prefixes': 0, 'uniform_block_words': 0, 'moves': 0, 'wrapped_moves': 0, 'minimum_sources': 0}
    digest = sha256()
    examples = []

    def audit(row, terminal):
        source = tuple(row['source'])
        original = literal_code(source)
        state = source
        for i, direction in row['path']:
            state, change = jump(state, i, direction)
            assert change == -3
        actual = literal_code(state)
        expected = [0] * len(source) if terminal else [max(original[(i - 3) % len(source)] - 3, 0) for i in range(len(source))]
        assert actual == expected
        assert 3 * len(row['path']) == sum(original) - sum(actual)
        if terminal:
            assert state == tuple(range(len(source)))
        displacements = [source[i] - i for i in range(len(source))]
        if max(displacements) - min(displacements) <= len(source):
            after = [state[i] - i for i in range(len(source))]
            assert max(after) - min(after) <= len(source)
            counts['minimum_sources'] += 1
        counts['moves'] += len(row['path'])
        counts['wrapped_moves'] += sum(i + 3 >= len(source) for i, _ in row['path'])
        digest.update(repr((source, row['path'], state)).encode())
        if len(examples) < 6:
            examples.append(row)

    for a, b, extra, wrapped, mixed in product((0, 3, 6, 12), (0, 3, 6, 12), (3, 9), (False, True), (False, True)):
        if a + b == 0:
            continue
        n = a + b + extra
        zero = n - 2 if wrapped else 0
        code = [rng.choice((0, 0, 3, 6, 12)) for _ in range(n)]
        pattern = [0] + [3] * a + [0] + [3] * b + [0]
        for i, value in enumerate(pattern):
            code[(zero + i) % n] = rng.choice((3, 6, 12)) if mixed and value else value
        if not mixed:
            code = [3 if c else 0 for c in code]
        row = perfect_two_gap_clipping(lift_from_code(code), zero, a, b)
        audit(row, False)
        counts['two_gap_prefixes'] += 1

    for trial in range(96):
        count = 1 + trial % 4
        blocks, code = [], []
        for k in range(count):
            code += [0] * rng.randrange(0, 4)
            length = 3 * rng.randrange(1, 4)
            height = rng.choice((1, 2, 3, 4, 5, 8, 12, 20, 31))
            blocks.append((len(code), length))
            code += [height] * length
            code += [rng.choice((0, 3, 6)) for _ in range(rng.randrange(0, 4))]
        packet = len(code)
        code += [0, 0, 0]
        shift = rng.randrange(len(code))
        rotated = [code[(i - shift) % len(code)] for i in range(len(code))]
        blocks = [((s + shift) % len(code), length) for s, length in blocks]
        row = uniform_blocks_word(lift_from_code(rotated), blocks, (packet + shift) % len(code))
        audit(row, True)
        counts['uniform_block_words'] += 1
    report = dict(complete=True, **counts, digest=digest.hexdigest(),
                  constructor_sha256=sha256((HERE / 'perfect_support.py').read_bytes()).hexdigest(),
                  verification='independent literal periodic inversion counts and actual four-cell rotations',
                  scope='two-gap perfect clipping and shared uniform-block sorting; not universal support coverage')
    (HERE / 'perfect_support_verification.json').write_text(json.dumps(report, indent=2) + '\n')
    (HERE / 'perfect_support_examples.json').write_text(json.dumps(examples, indent=2) + '\n')
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
