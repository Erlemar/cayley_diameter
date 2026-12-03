"""Global mixed-direction sorters with protected charged cores.

For residue r=R mod3 in {1,2}, a core has values (B,C,R), with
B,C divisible3 and >=R+3-r. Every other code is divisible3 and a
shared zero packet is outside all cores. Each core costs waste2r.
The source may be nonminimum. A compatible six-cell motif creates
one residue-one core with waste four, giving total waste six.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
THEORY = Path('/home/artgor/cayley/theory/diameter')
sys.path.insert(0, str(THEORY / 'band'))
sys.path.insert(0, str(THEORY / 'exact_upper_codex'))
from code_finish import right_code
from nr_check import apply_move, check_path, ell


def jump_code(code, start, direction):
    """The proved three-adjacent-pass rule, including cyclic windows."""
    n = len(code)
    out = code[:]
    change = 0
    for offset in ((0, 1, 2) if direction == 1 else (2, 1, 0)):
        i, j = (start + offset) % n, (start + offset + 1) % n
        a, b = out[i], out[j]
        if a > b:
            out[i], out[j] = b, a - 1
            change -= 1
        else:
            out[i], out[j] = b + 1, a
            change += 1
    return out, change


def core_word(w, core, packet):
    """Return a complete word of waste two or four for a residue-one/two core."""
    source = tuple(w)
    n = len(source)
    if sorted(value % n for value in source) != list(range(n)) or sum(source) != n * (n - 1) // 2:
        raise ValueError('Use a degree-zero affine permutation')
    if n < 6:
        raise ValueError('The protected core and zero packet need six distinct cells')
    core %= n
    packet %= n
    code = right_code(source)
    protected = {(core + i) % n for i in range(3)}
    if protected.intersection((packet + i) % n for i in range(3)):
        raise ValueError('The zero packet must avoid the protected core')
    if any(code[(packet + i) % n] for i in range(3)):
        raise ValueError('Use an actual zero packet')
    B, C, R = (code[(core + i) % n] for i in range(3))
    residue = R % 3
    if B % 3 or C % 3 or residue not in (1, 2) or R < 1 or min(B, C) < R + 3 - residue:
        raise ValueError('Use B,C divisible3, R=1/2 mod3 and B,C>=R+3-(R mod3)')
    if any(code[i] % 3 for i in range(n) if i not in protected):
        raise ValueError('Every code outside the core must be divisible3')
    word, changes, rounds, sweeps = [], [], 0, []
    state = source

    def perform(start, direction, expected_change=None):
        nonlocal state, code
        next_code, code_change = jump_code(code, start, direction)
        state, change = apply_move(state, start % n, direction)
        assert code_change == change
        if expected_change is not None and change != expected_change:
            raise AssertionError(('wrong length change', start, direction, change))
        code = next_code
        word.append((start % n, direction))
        changes.append(change)

    while True:
        tail = (core + 2) % n
        count, examined = 0, 0
        while (packet - 1) % n != tail:
            predecessor = (packet - 1) % n
            if predecessor in {(core + i) % n for i in range(3)}:
                raise AssertionError('A packet sweep reached the wrong core boundary')
            if code[predecessor]:
                before = code[:]
                head = code[predecessor]
                assert head >= 3 and head % 3 == 0
                perform(predecessor, 1, -3)
                expected = before[:]
                expected[predecessor] = 0
                expected[packet] = 0
                expected[(packet + 1) % n] = 0
                expected[(packet + 2) % n] = head - 3
                assert code == expected
                count += 1
            packet = predecessor
            examined += 1
            assert examined <= n - 3
        assert packet == (core + 3) % n
        assert [code[(packet + i) % n] for i in range(3)] == [0, 0, 0]
        B, C, R = (code[(core + i) % n] for i in range(3))
        assert min(B, C) >= R + 3 - residue and R % 3 == residue
        sweeps.append(dict(core=core, packet=packet, core_code=(B, C, R),
                           perfect_jumps=count, examined=examined))
        if R == residue:
            break
        assert R >= residue + 3
        before = code[:]
        old_core = core
        for i in range(3):
            perform(old_core + i, -1, -3)
        expected = before[:]
        for i in range(3):
            expected[(old_core + i) % n] = 0
        for i, value in enumerate((B - 3, C - 3, R - 3)):
            expected[(old_core + 3 + i) % n] = value
        assert code == expected
        packet = old_core
        core = (old_core + 3) % n
        rounds += 1

    closing_start = core
    if residue == 1:
        perform(core, -1, -3)
        perform(core + 1, 1)
        perform(core + 1, 1)
        assert sorted(changes[-2:]) == [-3, -1]
    else:
        before = code[:]
        perform(core, 1)
        perform(core + 1, -1, -1)
        perform(core, -1, -3)
        perform(core + 1, 1)
        assert sorted((changes[-4], changes[-1])) == [-3, -1]
        expected = before[:]
        for i, value in enumerate((0, 0, 0, B - 3, C - 3, 0)):
            expected[(core + i) % n] = value
        assert code == expected
    assert all(value % 3 == 0 for value in code)
    assert [code[(closing_start + i) % n] for i in range(3)] == [0, 0, 0]
    closing_length = len(word)
    waste = 2 * residue
    assert 3 * closing_length + ell(state) - ell(source) == waste
    assert right_code(state) == code
    packet = closing_start
    remaining = sum(code)
    while remaining:
        predecessor = (packet - 1) % n
        if code[predecessor]:
            perform(predecessor, 1, -3)
            remaining -= 3
        packet = predecessor
    assert state == tuple(range(n))
    assert check_path(source, word)
    assert 3 * len(word) - ell(source) == waste
    return dict(source=source, source_code=right_code(source), path=word,
                changes=changes, moves=len(word), waste=waste, rounds=rounds,
                sweeps=sweeps, normalization_moves=closing_length,
                residue=residue,
                scope='one protected charged core with the stated packet and code hypotheses')


def multi_core_word(w, cores, packet):
    """Sort disjoint three-cell cores using one cyclic zero packet."""
    source = tuple(w)
    n = len(source)
    if n < 6 or sorted(value % n for value in source) != list(range(n)) or sum(source) != n * (n - 1) // 2:
        raise ValueError('Use a degree-zero affine permutation with at least six cells')
    code = right_code(source)
    active = {}
    used = set()
    for identifier, start in enumerate(cores):
        start %= n
        cells = {(start + i) % n for i in range(3)}
        if used.intersection(cells):
            raise ValueError('Protected cores must be disjoint')
        used.update(cells)
        B, C, R = (code[(start + i) % n] for i in range(3))
        residue = R % 3
        if residue not in (1, 2) or B % 3 or C % 3 or min(B, C) < R + 3 - residue:
            raise ValueError('Every core needs the stated dominance and residue conditions')
        active[identifier] = dict(start=start, residue=residue)
    if not active:
        raise ValueError('Use at least one protected core')
    if any(code[i] % 3 for i in range(n) if i not in used):
        raise ValueError('Every code outside the cores must be divisible3')
    packet %= n
    if used.intersection((packet + i) % n for i in range(3)) or any(code[(packet + i) % n] for i in range(3)):
        raise ValueError('The shared packet must be three zeros outside all cores')
    initial_packet = packet
    waste = 2 * sum(data['residue'] for data in active.values())
    state = source
    word, changes, events = [], [], []

    def perform(start, direction, expected_change=None):
        nonlocal state, code
        next_code, code_change = jump_code(code, start, direction)
        state, change = apply_move(state, start % n, direction)
        assert code_change == change
        if expected_change is not None and change != expected_change:
            raise AssertionError(('wrong length change', start, direction, change))
        word.append((start % n, direction))
        changes.append(change)
        code = next_code

    while active:
        occupied = {(data['start'] + i) % n: (identifier, i)
                    for identifier, data in active.items() for i in range(3)}
        examined = 0
        while (packet - 1) % n not in occupied:
            predecessor = (packet - 1) % n
            assert code[predecessor] % 3 == 0
            if code[predecessor]:
                perform(predecessor, 1, -3)
            packet = predecessor
            examined += 1
            assert examined <= n
        identifier, offset = occupied[(packet - 1) % n]
        assert offset == 2
        start = active[identifier]['start']
        residue = active[identifier]['residue']
        B, C, R = (code[(start + i) % n] for i in range(3))
        assert min(B, C) >= R + 3 - residue and R % 3 == residue
        assert packet == (start + 3) % n
        assert [code[(packet + i) % n] for i in range(3)] == [0, 0, 0]
        event = dict(identifier=identifier, start=start, core_code=(B, C, R),
                     residue=residue, examined=examined, path_offset=len(word))
        before = code[:]
        if R > residue:
            for i in range(3):
                perform(start + i, -1, -3)
            expected = before[:]
            for i, value in enumerate((0, 0, 0, B - 3, C - 3, R - 3)):
                expected[(start + i) % n] = value
            assert code == expected
            active[identifier]['start'] = (start + 3) % n
            event['action'] = 'shift_and_reduce'
        else:
            if residue == 1:
                perform(start, -1, -3)
                perform(start + 1, 1)
                perform(start + 1, 1)
                assert sorted(changes[-2:]) == [-3, -1]
            else:
                perform(start, 1)
                perform(start + 1, -1, -1)
                perform(start, -1, -3)
                perform(start + 1, 1)
                assert sorted((changes[-4], changes[-1])) == [-3, -1]
            expected = before[:]
            # The final sixth entry was an unchanged member of the packet.
            for i, value in enumerate((0, 0, 0, B - 3, C - 3, 0)):
                expected[(start + i) % n] = value
            assert code == expected
            del active[identifier]
            event['action'] = 'close'
        events.append(event)
        packet = start
        new_occupied = {(data['start'] + i) % n for data in active.values() for i in range(3)}
        assert len(new_occupied) == 3 * len(active)
        assert not new_occupied.intersection((packet + i) % n for i in range(3))
        assert [code[(packet + i) % n] for i in range(3)] == [0, 0, 0]
        assert all(code[i] % 3 == 0 for i in range(n) if i not in new_occupied)
    normalization_moves = len(word)
    assert all(value % 3 == 0 for value in code)
    assert 3 * normalization_moves + ell(state) - ell(source) == waste
    assert right_code(state) == code
    remaining = sum(code)
    while remaining:
        predecessor = (packet - 1) % n
        if code[predecessor]:
            perform(predecessor, 1, -3)
            remaining -= 3
        packet = predecessor
    assert state == tuple(range(n))
    assert check_path(source, word) and 3 * len(word) - ell(source) == waste
    return dict(source=source, source_code=right_code(source), cores=tuple(cores),
                initial_packet=initial_packet, path=word, changes=changes,
                moves=len(word), waste=waste, events=events,
                normalization_moves=normalization_moves,
                scope='disjoint charged cores with dominance and one shared zero packet')


def motif_word(w, start):
    """Sort an all-compatible source containing (0,A,0,B,C,0), A<=B,C."""
    source = tuple(w)
    n = len(source)
    start %= n
    code = right_code(source)
    if n < 6 or any(value % 3 for value in code):
        raise ValueError('Use an all-compatible source with at least six cells')
    z, A, zz, B, C, zzz = (code[(start + i) % n] for i in range(6))
    if z or zz or zzz or min(A, B, C) <= 0 or A > min(B, C):
        raise ValueError('Use the stated six-cell motif with A<=B,C')
    state = source
    prefix, changes = [(start + 1, 1), (start + 2, -1)], []
    for i, direction in prefix:
        state, change = apply_move(state, i % n, direction)
        changes.append(change)
    assert changes == [1, -3]
    expected = code[:]
    for i, value in enumerate((0, 0, 0, B, C, A - 2)):
        expected[(start + i) % n] = value
    assert right_code(state) == expected
    result = core_word(state, start + 3, start)
    word = [(i % n, d) for i, d in prefix] + result['path']
    assert check_path(source, word) and 3 * len(word) - ell(source) == 6
    return dict(source=source, source_code=code, start=start,
                path=word, changes=changes + result['changes'], moves=len(word),
                waste=6, rounds=result['rounds'], sweeps=result['sweeps'],
                normalization_moves=2 + result['normalization_moves'],
                scope='compatible source containing the stated six-cell motif')
