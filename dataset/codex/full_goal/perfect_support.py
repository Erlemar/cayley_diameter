"""Perfect two-gap clipping and a shared-packet sorter for uniform blocks."""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
BRANCH = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BRANCH / 'zero_corridor_review/general_compatible_goal'))
sys.path.insert(0, str(BRANCH / 'full_goal/binary_front'))
from clipping_factor import clipping_factor, substitute_factor_word, lift_from_code
from protected_core import jump_code
from code_finish import right_code, finish_right
from nr_check import apply_move, check_path, ell


def binary_two_gap_word(code, zero, first, second):
    code = list(code)
    n = len(code)
    if (n < 6 or first < 0 or second < 0 or first % 3 or second % 3
            or first + second < 3 or first + second + 3 > n
            or any(c not in (0, 3) for c in code)):
        raise ValueError('Use two consecutive 3-divisible run lengths and three distinct zeros')
    zero %= n
    expected = [0] + [3] * first + [0] + [3] * second + [0]
    if any(code[(zero + i) % n] != c for i, c in enumerate(expected)):
        raise ValueError('The chosen inter-zero support gaps must be actual')
    source = lift_from_code(code)
    state = source
    word = []

    def perform(start, direction):
        nonlocal state, code
        predicted, delta = jump_code(code, start, direction)
        state, actual = apply_move(state, start % n, direction)
        assert actual == delta == -3
        code = predicted
        word.append((start % n, direction))

    def hole_pass(start, length):
        assert code[(start + length) % n] == 0
        for offset in range(length - 3, -1, -3):
            perform(start + offset, -1)

    hole_pass(zero + 1, first)
    hole_pass(zero + 2, first + second)
    core, packet = (zero + 3) % n, zero
    length = first + second
    assert [code[(core + i) % n] for i in range(length)] == [1] * first + [2] * second
    protected = {(core + i) % n for i in range(length)}
    examined = 0
    while (packet - 1) % n != (core + length - 1) % n:
        head = (packet - 1) % n
        assert head not in protected and code[head] in (0, 3)
        if code[head]:
            perform(head, 1)
        packet = head
        examined += 1
        assert examined <= n - length
    hole_pass(core, length)
    hole_pass(core + first + 1, second)
    assert right_code(state) == code == [0] * n
    assert state == tuple(range(n)) and check_path(source, word)
    assert 3 * len(word) == ell(source)
    return dict(source=source, source_code=right_code(source), path=word,
                moves=len(word), waste=0, zero=zero, first_gap=first,
                second_gap=second, scope='perfect binary factor under two adjacent divisible run lengths')


def perfect_two_gap_clipping(w, zero, first, second):
    row = clipping_factor(w, 3)
    if any(c % 3 for c in row['source_code']):
        raise ValueError('The original source must be compatible')
    word = binary_two_gap_word(row['factor_code'], zero, first, second)['path']
    result = substitute_factor_word(w, 3, word)
    assert result['prefix_waste'] == 0 and all(c == -3 for c in result['changes'])
    return dict(result, zero=zero % len(w), first_gap=first, second_gap=second,
                scope='perfect compatible clipping from two adjacent support-run lengths divisible by three')


def uniform_blocks_word(w, blocks, packet):
    """Clear arbitrary positive uniform 3k blocks sharing a zero triple."""
    source = tuple(w)
    n = len(source)
    if n < 6 or sum(source) != n * (n - 1) // 2 or sorted(x % n for x in source) != list(range(n)):
        raise ValueError('Use a degree-zero affine source')
    code = right_code(source)
    blocks = [dict(start=s % n, length=l) for s, l in blocks]
    owned = set()
    for block in blocks:
        s, length = block['start'], block['length']
        positions = {(s + i) % n for i in range(length)}
        if length < 3 or length % 3 or length + 3 > n or owned.intersection(positions):
            raise ValueError('Use disjoint uniform blocks of positive length divisible by three')
        height = code[s]
        if height < 1 or any(code[i] != height for i in positions):
            raise ValueError('Every protected block must have one positive uniform height')
        block['height'] = height
        owned.update(positions)
    packet %= n
    if any(code[(packet + i) % n] for i in range(3)) or owned.intersection((packet + i) % n for i in range(3)):
        raise ValueError('Use a disjoint actual zero triple')
    if any(c % 3 for i, c in enumerate(code) if i not in owned):
        raise ValueError('All complement codes must be divisible by three')
    state = source
    word, events = [], []

    def perform(start, direction):
        nonlocal state, code
        predicted, delta = jump_code(code, start, direction)
        state, actual = apply_move(state, start % n, direction)
        assert actual == delta == -3
        code = predicted
        word.append((start % n, direction))

    while blocks:
        tails = {(b['start'] + b['length'] - 1) % n: b for b in blocks}
        protected = {(b['start'] + i) % n for b in blocks for i in range(b['length'])}
        examined = 0
        while (packet - 1) % n not in tails:
            head = (packet - 1) % n
            assert head not in protected and code[head] % 3 == 0
            if code[head]:
                perform(head, 1)
            packet = head
            examined += 1
            assert examined <= n
        block = tails[(packet - 1) % n]
        old_start, length, height = block['start'], block['length'], block['height']
        assert packet == (old_start + length) % n
        passes = min(height, 3)
        for step in range(passes):
            core = old_start + step
            for offset in range(length - 3, -1, -3):
                perform(core + offset, -1)
        packet = old_start
        assert all(code[(packet + i) % n] == 0 for i in range(3))
        if height <= 3:
            blocks.remove(block)
            action = 'clear'
        else:
            block['start'] = (old_start + 3) % n
            block['height'] = height - 3
            assert all(code[(block['start'] + i) % n] == height - 3 for i in range(length))
            action = 'reduce'
        events.append(dict(start=old_start, length=length, height=height, passes=passes, action=action))
    assert right_code(state) == code and all(c % 3 == 0 for c in code)
    tail = finish_right(state)
    assert tail is not None
    for start, direction in tail:
        perform(start, direction)
    assert state == tuple(range(n)) and check_path(source, word)
    assert 3 * len(word) == ell(source)
    return dict(source=source, source_code=right_code(source), path=word,
                moves=len(word), waste=0, events=events,
                scope='arbitrarily many uniform 3k blocks at arbitrary positive heights, one shared zero packet')
