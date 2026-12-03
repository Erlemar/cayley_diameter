"""Check an exact cycle-mean upper bound against a complete stream of Claude's bad windows.

Each line of the potential is a vertex word and a signed integer. Omitted vertices have
potential zero. Every edge in the window file is checked, including edges between SCCs.
"""
from argparse import ArgumentParser
from collections import deque
from fractions import Fraction
from hashlib import sha256
from pathlib import Path


def word_id(word):
    if not word or not all('0' <= ch <= '5' for ch in word):
        raise ValueError(f'Invalid alphabet in {word!r}')
    return int(word, 8)


def edge(word, length, bound):
    if len(word) != length or length < 2:
        raise ValueError(f'Inconsistent window length in {word!r}')
    code = word_id(word)
    head_mask = (1 << (3*(length-1))) - 1
    return code >> 3, code & head_mask, bound.denominator*((code & 7) % 3) - bound.numerator


def load_potential(path, length):
    potential = {}
    with path.open(encoding='ascii') as source:
        for line in source:
            word, value = line.split()
            if len(word) != length-1:
                raise ValueError(f'Wrong potential vertex length in {word!r}')
            key = word_id(word)
            if key in potential:
                raise ValueError(f'Duplicate potential value at {word}')
            potential[key] = int(value)
    return potential


def verify(windows, potential, length, bound, expected_edges):
    count = 0
    digest = sha256()
    with windows.open('rb') as lines:
        for raw in lines:
            digest.update(raw)
            word = raw.strip().decode('ascii')
            if not word:
                continue
            a, b, cost = edge(word, length, bound)
            if potential.get(b, 0)-potential.get(a, 0) < cost:
                raise ValueError(f'Potential inequality fails on {word}')
            count += 1
    if count != expected_edges:
        raise ValueError(f'Expected {expected_edges} input edges, read {count}')
    return digest.hexdigest()


def verify_unique_period(windows, potential, length, bound, period):
    """Check which closed walks attain the mean certified by the potential."""
    word_id(period)
    if sum(int(d) % 3 for d in period) != len(period) * bound:
        raise ValueError('The proposed period does not attain the stated mean')
    repeated = period * (1 + (length + len(period) - 1) // len(period))
    phases = {repeated[i:i + length] for i in range(len(period))}
    expected = {word_id(w[:-1]): word_id(w[-1]) for w in phases}
    if len(expected) != len(period):
        raise ValueError('Supply one simple cycle with distinct prefix vertices')

    # Low six bits encode outgoing digits. High six encode incoming digits.
    incident = {}
    leading_shift = 3 * (length - 2)
    vertex_mask = (1 << (3 * (length - 1))) - 1
    tight = 0
    with windows.open(encoding='ascii') as source:
        for line in source:
            word = line.strip()
            if not word:
                continue
            tail, head, cost = edge(word, length, bound)
            slack = potential.get(head, 0) - potential.get(tail, 0) - cost
            if slack < 0:
                raise ValueError(f'Potential inequality fails on {word}')
            if slack == 0:
                outgoing = 1 << (head & 7)
                if incident.get(tail, 0) & outgoing:
                    raise ValueError(f'Duplicate tight edge {word}')
                incident[tail] = incident.get(tail, 0) | outgoing
                incident[head] = incident.get(head, 0) | (1 << (6 + (tail >> leading_shift)))
                tight += 1

    # Removing a source or sink preserves every directed cycle. The entire
    # surviving graph must consist of the supplied cycle and its edges.
    queue = deque(v for v, bits in incident.items() if not (bits & 63 and bits >> 6))
    while queue:
        v = queue.popleft()
        bits = incident.pop(v, 0)
        for d in range(6):
            if bits & (1 << d):
                succ = ((v << 3) | d) & vertex_mask
                incident[succ] &= ~(1 << (6 + (v >> leading_shift)))
                if not incident[succ] >> 6:
                    queue.append(succ)
            if bits & (1 << (6 + d)):
                pred = (d << leading_shift) | (v >> 3)
                incident[pred] &= ~(1 << (v & 7))
                if not incident[pred] & 63:
                    queue.append(pred)
    if {v: bits & 63 for v, bits in incident.items()} != {v: 1 << d for v, d in expected.items()}:
        raise ValueError('The remaining tight edges differ from the proposed cycle')
    return tight


def controls():
    from tempfile import TemporaryDirectory
    # A 4-cycle attaining 3/4, and a directed bridge joining two self-loops.
    tests = [
        ('1011 0111 1110 1101', '101 2\n011 3\n111 4\n110 1\n', '3/4'),
        ('00 01 11', '', '1'),
    ]
    with TemporaryDirectory() as tmp:
        path, values = (Path(tmp)/x for x in ('windows', 'potential'))
        for words, h, num in tests:
            ws = words.split()
            path.write_text('\n'.join(ws)+'\n')
            values.write_text(h)
            length = len(ws[0])
            potential = load_potential(values, length)
            verify(path, potential, length, Fraction(num), len(ws))
            verify_unique_period(path, potential, length, Fraction(num), '1011' if length == 4 else '1')
            try:
                verify(path, potential, length, Fraction(num)-Fraction(1, 100000), len(ws))
            except ValueError as err:
                if 'inequality fails' not in str(err):
                    raise
            else:
                raise AssertionError('Accepted a bound below an attaining cycle')
        path.write_text('11\n44\n')
        try:
            verify_unique_period(path, {}, 2, Fraction(1), '1')
        except ValueError as err:
            if 'remaining tight edges' not in str(err):
                raise
        else:
            raise AssertionError('Accepted one of two different attaining cycles as unique')
    print('Passed exact equality, strict violation, and directed bridge controls.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('windows', type=Path, nargs='?')
    parser.add_argument('potential', type=Path, nargs='?')
    parser.add_argument('--length', type=int)
    parser.add_argument('--bound', type=Fraction)
    parser.add_argument('--edges', type=int)
    parser.add_argument('--unique-period', help='Certify all closed walks attaining the bound')
    args = parser.parse_args()
    controls()
    supplied = [v is not None for v in (args.windows, args.potential, args.length, args.bound, args.edges)]
    if any(supplied) or args.unique_period is not None:
        if not all(supplied) or args.length < 2 or args.edges < 0:
            parser.error('Supply both files, --length, --bound and the expected --edges count.')
        h = load_potential(args.potential, args.length)
        digest = verify(args.windows, h, args.length, args.bound, args.edges)
        print('Verified mean at most', args.bound, 'on', args.edges, 'input edges, SHA-256', digest)
        if args.unique_period is not None:
            tight = verify_unique_period(args.windows, h, args.length, args.bound, args.unique_period)
            print('Every attaining cycle repeats', args.unique_period, 'up to rotation.',
                  'Tight edges before pruning', tight)
