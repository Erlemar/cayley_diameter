"""Check the original labeled seam, its line-reading distance and its integer credit."""
from functools import cache
from hashlib import sha256
from pathlib import Path
import re
import tarfile

from verify_claude_ring_history_family import CLOSE, TESTER, move
from verify_tight_ring_charts import ring_from_digits


RINGS = (
    ('231113001253', 0, 3, '8< 15> 12> 17> 9> 10> 8<'),
    ('2311130012530', 0, 4, '19> 8< 15> 12> 17> 9> 10> 8<'),
    ('23111300125300', 0, 5, '18< 10< 9< 12> 14> 12> 19> 20> 19>'),
    ('23111300125411', 1, 5, '23> 21> 9< 16> 13> 18> 10> 11> 9<'),
    ('23111300125324', 1, 2, '9< 19> 16> 13> 18> 21> 22> 10> 11> 9<'),
    ('231113001255424', 1, 0, '9< 16> 13> 18> 22> 26< 26< 23> 25< 10> 11> 9<'),
)


def parse(text):
    return [(int(s), d) for s, d in re.findall(r'(\d+)([<>])', text)]


def exclude_shorter(line, target, given):
    # The relative permutation sorts precisely when the specified state is reached.
    ranks = {v: i for i, v in enumerate(target)}
    start = tuple(ranks[v] for v in line)
    inv = sum(x > y for i, x in enumerate(start) for y in start[i+1:])
    assert inv%2 == given%2

    @cache
    def reaches(seq, inversions, left):
        if inversions == 0:
            return True
        if left < 0 or inversions > 3*left:
            return False
        for s in range(len(seq)-3):
            segment = seq[s:s+4]
            for direct in (True, False):
                if direct:
                    after = inversions+sum(1 if segment[0] < v else -1 for v in segment[1:])
                    rotated = segment[1:] + segment[:1]
                else:
                    after = inversions+sum(1 if v < segment[-1] else -1 for v in segment[:-1])
                    rotated = segment[-1:] + segment[:-1]
                if after <= 3*(left-1) and reaches(seq[:s]+rotated+seq[s+4:], after, left-1):
                    return True
        return False
    assert not reaches(start, inv, given-2)
    visited = reaches.cache_info().currsize
    reaches.cache_clear()
    return visited


def main():
    original = Path(__file__).with_name('CLAUDE_ring_history_2.tgz')
    assert sha256(original.read_bytes()).hexdigest() == '8a1407e46d353b0001e4622ef7451ec4701e27cf2f998729fdbe8face75a5a40'
    for digits, shift, expected, text in RINGS:
        right, left, affine = ring_from_digits(digits)
        a, b, n = len(right), len(left), len(affine)
        p = (b-4)//3
        assert b == 3*p+4 and right[0] == 0 and 5 in left
        starts = sorted(set(right)-{0}|{5}, reverse=True)
        base = (right[-1]+4+3*p)%n
        board = [y%n for y in affine]
        for j in range(p):
            for s in starts:
                move(board, (s+3*j)%n, '>')
        def ranks():
            return tuple((board[(base+i)%n]-base)%n for i in range(n))
        line = ranks()
        target = tuple(range(shift)) + tuple(v+shift for v in TESTER) + tuple(range(shift+13, n))
        reading = parse(text)
        for s, direction in reading:
            assert 0 <= s <= n-4
            move(board, (base+s)%n, direction)
        assert ranks() == target
        states = exclude_shorter(line, target, len(reading))
        for s, direction in CLOSE:
            move(board, (base+shift+s)%n, direction)
        assert board == list(range(n))
        credit = 4+4*(a-7)-3*len(reading)
        total, cap = p*a+len(reading)+11, (a*b+4)//3
        assert credit == expected and 3*total == a*b+9-credit
        assert total-cap == (7-credit)//3
        if not shift:
            with tarfile.open(original) as archive:
                name = next(x.name for x in archive if x.name.endswith('/hist_'+digits+'.txt'))
                rows = archive.extractfile(name).read().decode().splitlines()
                assert parse(next(r for r in rows if r.startswith('READING ') and ' moves on line' in r)) == reading
        print(digits, 'sites', n, 'shortest reading', len(reading), 'states', states,
              'credit', credit, 'word length', total, 'type bound', cap, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
