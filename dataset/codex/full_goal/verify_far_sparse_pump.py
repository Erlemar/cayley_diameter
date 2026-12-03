"""Independent target/endpoint replay of noncentral fixed-plan pumping."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import random
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'zero_corridor_review'))
from verify_zero_corridor import literal_code
from far_sparse_pump import far_sparse_word, BUNDLED


def literal_move(w, start, direction):
    n = len(w)
    values = [w[(start + j) % n] + ((start + j) // n) * n for j in range(4)]
    shifted = values[1:] + values[:1] if direction == 1 else values[-1:] + values[:-1]
    out = list(w)
    for j, target in enumerate(shifted):
        quotient, index = divmod(start + j, n)
        out[index] = target - quotient * n
    return tuple(out)


def main():
    rng = random.Random(2026112062)
    targets = [((1, 0), 47, (49, 49))]
    for m in (2, 3, 4):
        for tau in permutations(range(m)):
            if any(i == value for i, value in enumerate(tau)):
                continue
            for trial in range(3):
                base = tuple(rng.choice((8, 9, 10)) for _ in range(m))
                base_n = m + sum(base)
                offsets = [b for b in range(1, base_n)
                           if abs(base_n - 2 * b) <= 3 and b % 3 and (base_n - b) % 3]
                if not offsets:
                    continue
                b0 = rng.choice(offsets)
                additions = [rng.randrange(1, 4) for _ in range(m)]
                L = rng.randrange(sum(additions) + 1)
                gaps = tuple(g + 3 * extra for g, extra in zip(base, additions))
                b = b0 + 3 * L
                if abs(m + sum(gaps) - 2 * b) <= 3:
                    b = b0
                targets.append((tau, b, gaps))
    examples, moves, wraps, maximum_n = [], 0, 0, 0
    digest = sha256()
    for tau, b, gaps in targets:
        result = far_sparse_word(tau, b, gaps)
        source = tuple(result['source'])
        n = len(source)
        assert sum(source) == n * (n - 1) // 2
        assert sorted(x % n for x in source) == list(range(n))
        points, at = [], 0
        for gap in gaps:
            points.append(at)
            at += gap + 1
        target = list(range(n))
        for j, point in enumerate(points):
            target[point] = points[tau[j]]
        target = [(value + b) % n for value in target]
        assert [value % n for value in source] == target
        displacement = [source[i] - i for i in range(n)]
        assert max(displacement) - min(displacement) <= n
        length = sum(literal_code(source))
        state = source
        for i, direction in result['path']:
            state = literal_move(state, i, direction)
        assert state == tuple(range(n))
        assert 3 * len(result['path']) - length == result['waste'] == 2 * (length % 3)
        bound = (n * n // 4 + 4) // 3
        assert len(result['path']) <= bound
        assert abs(n - 2 * b) > 3
        moves += len(result['path'])
        wraps += sum(i + 3 >= n for i, _ in result['path'])
        maximum_n = max(maximum_n, n)
        digest.update(repr((source, result['path'])).encode())
        examples.append(result)
    helper_hashes = {p.name: sha256(p.read_bytes()).hexdigest()
                     for p in (BUNDLED / 'frozen_bo_core.py', BUNDLED / 'frozen_bo_general.py')}
    report = dict(complete=True, noncentral_fixed_plan_words=len(targets),
                  literal_moves=moves, wrapped_moves=wraps, maximum_n=maximum_n,
                  named_n100_offset47_example=True, digest=digest.hexdigest(),
                  constructor_sha256=sha256((HERE / 'far_sparse_pump.py').read_bytes()).hexdigest(),
                  reviewed_helper_hashes=helper_hashes,
                  scope='far-offset pumping envelope; the full sparse or diameter covering theorem is not claimed')
    (HERE / 'far_sparse_pump_verification.json').write_text(json.dumps(report, indent=2) + '\n')
    (HERE / 'far_sparse_pump_examples.json').write_text(json.dumps(examples, indent=2, default=list) + '\n')
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
