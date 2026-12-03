"""Source-valid five-cell reserve-bank kernels; no universal closure claim.

The new state's inventory is two.  Its correction sum is -4, while its
cost potential is -1; the two agree modulo three.  Kernel construction
is replayed by the existing verifier and by an independent affine rule.
"""

from pathlib import Path
import copy
import hashlib
import json
import sys

sys.dont_write_bytecode = True
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(OLD))
from charged_bucket_probe import source, verify
from code_finish import finish_right, right_code
from nr_check import apply_move, check_path, ell

PERMS = ((0, 1, 2), (1, 2, 0), (2, 0, 1),
         (1, 0, 2), (0, 2, 1), (2, 1, 0))
LETTERS = {0: 'I', 3: 'A', 4: 'B', 5: 'C'}
BANKS = (
    ((0, 0),) * 5,
    ((0, 0), (1, -1), (0, 0), (0, 0), (0, 0)),
    ((0, 0), (0, 0), (1, -1), (0, 0), (0, 0)),
    ((0, 1), (0, 0), (1, -2), (0, 0), (0, 0)),
    ((0, 0), (1, -1), (0, 0), (0, 0), (1, -3)),
)
POTENTIAL = (0, -1, -1, -1, -1)


def independent_update(code, start, direction, minimum=9):
    """Check all height comparisons directly as affine inequalities."""
    out = list(code)
    comparisons = []
    change = 0
    for offset in ((0, 1, 2) if direction == 1 else (2, 1, 0)):
        j = start + offset
        a, b = out[j], out[j + 1]
        slope, intercept = a[0] - b[0], a[1] - b[1]
        if slope:
            inverted = slope > 0
            assert inverted == (slope * minimum + intercept > 0)
        else:
            inverted = intercept > 0
        comparisons.append(dict(at=j, difference=(slope, intercept),
                                inverted=inverted))
        if inverted:
            out[j], out[j + 1] = b, (a[0], a[1] - 1)
            change -= 1
        else:
            out[j], out[j + 1] = (b[0], b[1] + 1), a
            change += 1
    assert all(a in (0, 1) and a * minimum + b >= 0 for a, b in out)
    return tuple(out), change, comparisons


def make_row(types, weights, own, following, word, minimum=9):
    flat = tuple(x for triple in weights for x in triple)
    initial, correction, ordered = source(types, flat, own, following, 0, BANKS)
    code = initial
    trace, waste, wrong = [], 0, 0
    for start, direction in word:
        r = start % 3
        actor = start if direction == 1 else start + 3
        passive = start + 3 - r if direction == 1 else start + 2 - r
        wrong += (code[actor][0] != int(direction == 1))
        wrong += (code[passive][0] != int(direction == -1))
        code, change, signs = independent_update(code, start, direction, minimum)
        waste += 3 + change
        trace.append(dict(start=start, direction=direction, change=change,
                          code=code, comparisons=signs))
    allowance = POTENTIAL[own] - POTENTIAL[following]
    row = dict(types=types, own=own, following=following, special=0,
               charge_position=0, charge_style=BANKS, cost_potential=POTENTIAL,
               early=True, requires_zero_triple=False, allowed_wrong_carriers=0,
               certificate=dict(status='explicit', minimum_bulk=minimum,
                                weights=ordered, correction=correction,
                                budget=allowance - correction, waste=waste,
                                wrong_carriers=wrong, phase_A=[], phase_B=word,
                                initial_code=initial, output_code=code),
               independent_trace=trace)
    row = json.loads(json.dumps(row))
    assert wrong == 0
    assert correction + waste == allowance
    verify(row)
    return row


def build_rows():
    return {
        'IC_0_to_S': make_row((0, 5), ((0, 0, 0), (1, 0, 0)), 4, 0,
                             ((0, -1), (4, 1), (2, -1), (3, -1))),
        'IA_S_to_0': make_row((0, 3), ((1, 1, 1), (1, 0, 1)), 0, 4,
                             ((4, 1),)),
        'IB_S_to_0': make_row((0, 4), ((1, 1, 1), (1, 1, 0)), 0, 4,
                             ((5, 1),)),
        'CBCC_1_to_S': make_row((5, 4, 5, 5),
                               ((1, 0, 0), (1, 1, 0), (1, 0, 0), (1, 0, 0)),
                               4, 1, ((1, 1), (11, 1), (12, 1), (10, 1),
                                      (7, 1), (5, 1), (6, 1))),
    }


def old_ia_row():
    frozen = json.loads((OLD / 'paired_iabc_kernels.atlas.json').read_text())
    row = next(r for r in frozen if tuple(r['types']) == (0, 3) and
               r['own'] == 1 and r['following'] == 0 and not r['special'])
    row = copy.deepcopy(row)
    row['charge_style'], row['cost_potential'] = BANKS, POTENTIAL
    verify(row)
    return row


def identity_anchor(triples):
    """An empty two-phase anchor, with enough identity padding to embed."""
    assert triples >= 4 and triples % 2 == 0
    N = 3 * triples
    flat = (1,) * 5 + (0,) * (N // 2) + (1,) * (N // 2 - 5)
    row = make_row((0,) * triples,
                   tuple(tuple(flat[j:j + 3]) for j in range(0, N, 3)),
                   0, 0, ())
    row['early'], row['requires_zero_triple'] = False, True
    verify(row)
    return row


def physical_closed_replay(prefix_rows, bulk):
    """Use a closed bank ledger and an ordinary minimum physical source."""
    used_cells = sum(3 * len(row['types']) for row in prefix_rows)
    anchor_cells = 2 * bulk - used_cells
    assert anchor_cells >= 12 and anchor_cells % 6 == 0
    rows = list(prefix_rows) + [identity_anchor(anchor_cells // 3)]
    assert all(row['following'] == rows[(j + 1) % len(rows)]['own']
               for j, row in enumerate(rows))
    starts, sigma, B, at = [], [], [], 0
    for row in rows:
        starts.append(at)
        for kind, weights in zip(row['types'], row['certificate']['weights']):
            sigma.extend(at + x for x in PERMS[kind])
            B.extend(weights)
            at += 3
    n = at
    assert n == 2 * bulk and sum(B) == bulk
    assert all(B[i] == 1 for i, value in enumerate(sigma) if value > i)
    assert all(B[i] == 0 for i, value in enumerate(sigma) if value < i)
    state = tuple(sigma[i] + bulk - n * B[i] for i in range(n))
    initial = state
    assert sum(state) == n * (n - 1) // 2
    assert sorted(value % n for value in state) == list(range(n))
    displacement = [state[i] - i for i in range(n)]
    assert max(displacement) - min(displacement) <= n
    k = sum(kind != 0 for row in rows for kind in row['types'])
    assert ell(state) == bulk * bulk - k
    path, changes, local_checks = [], [], 0

    def execute(row, phase, origin):
        nonlocal state, local_checks
        cert = row['certificate']
        code = tuple(map(tuple, cert['initial_code']))
        if phase == 'phase_B' and not row.get('early', False):
            for start, direction in cert['phase_A']:
                code, _, _ = independent_update(code, start, direction)
        for start, direction in cert[phase]:
            code, predicted, _ = independent_update(code, start, direction)
            state, change = apply_move(state, (origin + start) % n, direction)
            assert change == predicted
            full_code = right_code(state)
            if row.get('early', False):
                expected = [a * bulk + b for a, b in code]
                actual = [full_code[(origin + i) % n] for i in range(len(code))]
                assert actual == expected
            path.append(((origin + start) % n, direction))
            changes.append(change)
            local_checks += 1

    execute(rows[-1], 'phase_A', starts[-1])
    for j in range(len(rows) - 2, -1, -1):
        row, origin = rows[j], starts[j]
        actual = right_code(state)
        expected = row['certificate']['initial_code']
        assert [actual[(origin + i) % n] for i in range(len(expected))] == [a * bulk + b for a, b in expected]
        execute(row, 'phase_A', origin)
        execute(row, 'phase_B', origin)
    execute(rows[-1], 'phase_B', starts[-1])
    assert all(value % 3 == 0 for value in right_code(state))
    prefix_length = len(path)
    tail = finish_right(state)
    assert tail is not None
    for start, direction in tail:
        state, change = apply_move(state, start, direction)
        assert change == -3
    path.extend(tail)
    assert state == tuple(range(n)) and check_path(initial, path)
    assert 3 * len(path) == bulk * bulk
    assert 3 * prefix_length + sum(changes) == k
    return dict(n=n, bulk=bulk, types=''.join(LETTERS[t] for row in rows for t in row['types']),
                source=initial, B=B, minimum_lift_length=ell(initial),
                displacement_spread=max(displacement) - min(displacement),
                moves=len(path), prefix_moves=prefix_length, waste=k,
                local_move_checks=local_checks, endpoint=state, path=path,
                scope='closed source-valid example; no universal bank-language claim')


def main():
    rows = build_rows()
    (HERE / 'reserve_bank_kernels.json').write_text(json.dumps(rows, indent=2) + '\n')
    old = old_ia_row()
    cases = []
    for delta in (0, 1, 2, 4, 8, 12):
        for reset in ('IA_S_to_0', 'IB_S_to_0'):
            cases.append(physical_closed_replay([rows[reset], rows['IC_0_to_S']], 12 + 3 * delta))
        cases.append(physical_closed_replay([rows['IA_S_to_0'], rows['CBCC_1_to_S'], old], 18 + 3 * delta))
    output = HERE / 'reserve_bank_physical_words.json'
    output.write_text(json.dumps(cases, indent=2) + '\n')
    report = dict(kernels=4, full_source_replays=len(cases),
                  complete_moves=sum(case['moves'] for case in cases),
                  literal_local_moves=sum(case['local_move_checks'] for case in cases),
                  all_kernels_uniform_height='every h >= 9 divisible by three',
                  bank_inventory=[sum(a for a, b in Z) for Z in BANKS],
                  bank_correction=[sum(b for a, b in Z) for Z in BANKS],
                  cost_potential=POTENTIAL,
                  kernels_sha256=hashlib.sha256((HERE / 'reserve_bank_kernels.json').read_bytes()).hexdigest(),
                  physical_words_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
                  scope='four expanded-bank kernels and closed examples; all-word closure remains open')
    (HERE / 'reserve_bank_verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
