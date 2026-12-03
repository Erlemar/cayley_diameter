"""Independent minimum-source, closed-ledger literal replay of six-tile rows.

This checker imports no code updater, native search, composer or finisher.
It rotates the periodic integer labels, recomputes all floor crossings,
and constructs its own perfect tail. Positive rows remain local results.
"""

from pathlib import Path
import argparse
import hashlib
import json

HERE = Path(__file__).resolve().parent
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
PERMS = {0: (0, 1, 2), 3: (1, 0, 2), 4: (0, 2, 1), 5: (2, 1, 0)}


def code(w):
    n = len(w)
    out = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            cross = (w[j] - w[i]) // n
            if cross < 0:
                out[i] -= cross
            else:
                out[j] += cross
    return out


def bucket_potential(w):
    return sum(abs(value // 3 - i // 3) for i, value in enumerate(w))


def jump(w, start, direction):
    n = len(w)
    labels = [w[(start + k) % n] + ((start + k) // n) * n for k in range(4)]
    rotated = labels[1:] + labels[:1] if direction == 1 else labels[-1:] + labels[:-1]
    out = list(w)
    for k in range(4):
        q, i = divmod(start + k, n)
        out[i] = rotated[k] - q * n
    return tuple(out)


def numeric_update(values, start, direction):
    out = values[:]
    change = 0
    for offset in ((0, 1, 2) if direction == 1 else (2, 1, 0)):
        j = start + offset
        a, b = out[j:j + 2]
        if a > b:
            out[j:j + 2] = b, a - 1
            change -= 1
        else:
            out[j:j + 2] = b + 1, a
            change += 1
    return out, change


def identity_anchor(N):
    assert N >= 12 and N % 6 == 0
    flat = [1] * 5 + [0] * (N // 2) + [1] * (N // 2 - 5)
    return dict(types=[0] * (N // 3), own=0, following=0, early=False,
                certificate=dict(weights=[flat[j:j + 3] for j in range(0, N, 3)],
                                 correction=0, phase_A=[], phase_B=[]))


def closed_replay(local, frozen, bulk):
    own, incoming = local['own'], local['following']
    before = []
    if own:
        reset = next(row for row in frozen if row['types'] == [0, 3] and
                     row['own'] == 0 and row['following'] == own and not row['special'])
        before.append(reset)
    following = []
    if incoming:
        kind = {1: 3, 2: 4, 3: 5}[incoming]
        emitter = next(row for row in frozen if row['types'] == [0, kind] and
                       row['own'] == incoming and row['following'] == 0 and not row['special'])
        following.append(emitter)
    rows = before + [local] + following
    N = sum(3 * len(row['types']) for row in rows)
    rows.append(identity_anchor(2 * bulk - N))
    assert all(row['following'] == rows[(j + 1) % len(rows)]['own']
               for j, row in enumerate(rows))
    sigma, weights, starts, offset, correction = [], [], [], 0, 0
    for row in rows:
        starts.append(offset)
        correction += row['certificate']['correction']
        for kind, triple in zip(row['types'], row['certificate']['weights']):
            sigma.extend(offset + x for x in PERMS[kind])
            weights.extend(triple)
            offset += 3
    n = offset
    assert n == 2 * bulk and sum(weights) == bulk
    source = tuple(sigma[i] + bulk - n * weights[i] for i in range(n))
    assert sum(source) == n * (n - 1) // 2
    assert sorted(x % n for x in source) == list(range(n))
    k = sum(kind != 0 for row in rows for kind in row['types'])
    assert sum(code(source)) == bulk * bulk + correction
    assert bucket_potential(source) == 2 * bulk * bulk // 3
    ordinary = correction == -k
    displacement = [source[i] - i for i in range(n)]
    if ordinary:
        assert all(weights[i] == int(value > i) for i, value in enumerate(sigma) if value != i)
        assert max(displacement) - min(displacement) <= n
    state, path, changes = source, [], []
    for row, origin in reversed(list(zip(rows[:-1], starts[:-1]))):
        cert = row['certificate']
        expected = [a * bulk + b for a, b in cert['initial_code']]
        actual = code(state)
        assert [actual[(origin + i) % n] for i in range(len(expected))] == expected
        for start, direction in cert['phase_A'] + cert['phase_B']:
            expected, predicted = numeric_update(expected, start, direction)
            actual_start = (origin + start) % n
            old_length = sum(actual)
            old_potential = bucket_potential(state)
            state = jump(state, actual_start, direction)
            actual = code(state)
            assert sum(actual) - old_length == predicted
            assert bucket_potential(state) == old_potential - 2
            assert [actual[(origin + i) % n] for i in range(len(expected))] == expected
            path.append((actual_start, direction))
            changes.append(predicted)
    values = code(state)
    assert all(c % 3 == 0 for c in values)
    packets = [i for i in range(n) if all(values[(i + k) % n] == 0 for k in range(3))]
    assert packets
    packet = packets[0]
    prefix_moves, remaining = len(path), sum(values)
    while remaining:
        start = (packet - 1) % n
        if values[start]:
            expected = values[:]
            head = values[start]
            assert head >= 3 and head % 3 == 0
            expected[start] = expected[packet] = expected[(packet + 1) % n] = 0
            expected[(packet + 2) % n] = head - 3
            old_potential = bucket_potential(state)
            state = jump(state, start, 1)
            values = code(state)
            assert values == expected and sum(values) == remaining - 3
            assert bucket_potential(state) == old_potential - 2
            path.append((start, 1))
            remaining -= 3
        packet = start
    assert state == tuple(range(n))
    assert 3 * len(path) == bulk * bulk
    prefix_waste = 3 * prefix_moves + sum(changes)
    assert correction + prefix_waste == 0
    return dict(n=n, bulk=bulk, local_types=local['types'], local_own=own,
                local_following=local['following'], source=source,
                source_code=code(source), source_length=bulk * bulk + correction,
                source_is_ordinary_minimum=ordinary,
                displacement_spread=max(displacement) - min(displacement),
                source_R=sum(x == 0 for x in weights),
                prefix_moves=prefix_moves, prefix_waste=prefix_waste,
                every_move_bucket_drop=2,
                complete_moves=len(path), endpoint=state, path=path,
                scope='closed literal replay; local rows do not prove all-word closure')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('catalogue')
    parser.add_argument('--output', default='repair6_literal_words.jsonl')
    parser.add_argument('--limit', type=int)
    args = parser.parse_args()
    input_path = HERE / args.catalogue
    data = json.loads(input_path.read_text())
    if isinstance(data, dict) and 'kernels' in data:
        rows = [row for row in data['kernels'] if row['certificate'] is not None]
    else:
        rows = [data] if data['certificate'] is not None else []
    if args.limit is not None:
        rows = rows[:args.limit]
    frozen = json.loads((OLD / 'paired_iabc_kernels.atlas.json').read_text())
    output = HERE / args.output
    count = moves = local_moves = 0
    with output.open('w') as target:
        for row in rows:
            for bulk in (21, 24, 30):
                result = closed_replay(row, frozen, bulk)
                target.write(json.dumps(result) + '\n')
                count += 1
                moves += result['complete_moves']
                local_moves += result['prefix_moves']
    report = dict(local_rows=len(rows), full_closed_source_words=count,
                  complete_moves=moves, prefix_moves=local_moves,
                  catalogue_sha256=hashlib.sha256(input_path.read_bytes()).hexdigest(),
                  words_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
                  independent_checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  scope='independent literal endpoints and source ledgers; all-word coverage remains open')
    output.with_suffix('.verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
