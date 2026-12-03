"""General sparse routing with shared-packet sinks and minimum gap eight.

Uses the proved weighted forest plan and its residue/phase construction,
then constructs a new background assignment and a literal wrapped word.
No search or alternate-plan fallback is used.
"""

from pathlib import Path
import importlib.util
import sys

sys.dont_write_bytecode = True
WORK = Path('/home/artgor/cayley/diameter_codex_2026_11_20')
CLAUDE = Path('/home/artgor/cayley/diameter_claude_2026_11_20/agents')
sys.path.insert(0, str(WORK))
from protected_core import multi_core_word
from code_finish import right_code
from nr_check import apply_move, check_path, ell
from residue_capacity import problem, make_lift


def load_helper(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


route = load_helper('_diameter_weighted_forest', CLAUDE / 'E_routing_lemma/routing_lemma.py')
blocks = load_helper('_diameter_phase_forest', CLAUDE / 'D_routing/blocks.py')
from lab import fast_finish


def certificate(tau, b, gaps, cut=0):
    d = problem(tau, b, gaps)
    n, m, a, v = d['n'], d['m'], d['a'], d['v']
    k = len(d['blocks'])
    if min(gaps) < 8 or b < 3 * m + 2 * k - 2 or a < 3 * m + k - 2:
        raise ValueError('Require every gap>=8, b>=3m+2k-2 and a>=3m+k-2')
    pts = [0]
    for gap in gaps[:-1]:
        pts.append(pts[-1] + gap + 1)
    owner = [None] * m
    for cycle, members in enumerate(d['blocks']):
        for point in members:
            owner[point] = cycle
    assert all(charge >= 0 for charge in d['charges'])
    weights = {cycle:charge % 3 for cycle, charge in enumerate(d['charges'])}
    terminals = {cycle for cycle, weight in weights.items() if weight == 1}
    chosen = route.budget_plan(owner, terminals, start=cut % m, weights=weights)
    assert route.check_plan(owner, chosen, terminals, weights=weights) <= 1
    planned = blocks.plan_residues(d, chosen)
    assert planned is not None
    residues, sinks = planned
    z = blocks.solve_z(d, residues, chosen)
    assert z is not None
    lam = [(z[i + 1] - z[i]) % 3 for i in range(m - 1)] + [(v - z[-1]) % 3]
    roles = ['unused'] * m
    for x in chosen:
        roles[x] = 'start'
        roles[(x + 1) % m] = 'end'
        assert lam[x] == residues[x]
    for sink in sinks:
        assert roles[sink] == 'unused'
        roles[sink] = 'sink'
    hops = {x:(2 - (gaps[x] - residues[x])) % 3 for x in chosen}

    begin, end = [''] * m, [''] * m
    lower, upper = [0] * m, [0] * m
    for i, gap in enumerate(gaps):
        if roles[i] == 'start':
            lower[i] = residues[i]
            upper[i] = lower[i] + 3 * ((gap - lower[i]) // 3)
        else:
            if roles[i] == 'end':
                begin[i] = 'L' * ((-residues[(i - 1) % m]) % 3)
            next_point = (i + 1) % m
            if roles[next_point] == 'start' and hops[next_point]:
                end[i] = 'R' * hops[next_point] + 'LL'
            elif roles[next_point] == 'sink':
                end[i] = 'RR'
            required_L = (begin[i] + end[i]).count('L')
            required_R = (begin[i] + end[i]).count('R')
            free = gap - len(begin[i]) - len(end[i])
            lower[i] = required_L + ((lam[i] - required_L) % 3)
            assert lower[i] - required_L <= free
            upper[i] = gap - required_R - ((gap - required_R - lam[i]) % 3)
        assert lower[i] % 3 == lam[i] and upper[i] >= lower[i]
    beta, sigma = len(chosen), len(sinks)
    assert sum(lower) <= 3 * beta + 2 * m
    assert sum(gaps) - sum(upper) <= 2 * m + 2 * sigma

    # Reserve one consecutive L triple in a flow gap, or an inert middle.
    packet_gap = min(chosen) if chosen else 0
    lower[packet_gap] += 3
    assert lower[packet_gap] <= upper[packet_gap]
    assert sum(lower) <= v <= sum(upper)
    extra = v - sum(lower)
    assert extra % 3 == 0
    counts = lower[:]
    for i in range(m):
        take = min(extra, upper[i] - counts[i])
        assert take % 3 == 0
        counts[i] += take
        extra -= take
    assert extra == 0
    strings = []
    for i, gap in enumerate(gaps):
        if roles[i] == 'start':
            strings.append('R' * (gap - counts[i]) + 'L' * counts[i])
        else:
            middle_L = counts[i] - (begin[i] + end[i]).count('L')
            middle_R = gap - len(begin[i]) - len(end[i]) - middle_L
            assert middle_L >= 0 and middle_R >= 0
            strings.append(begin[i] + 'R' * middle_R + 'L' * middle_L + end[i])
    left = [point + 1 + offset for point, string in zip(pts, strings)
            for offset, character in enumerate(string) if character == 'L']
    source = make_lift(tau, b, gaps, counts, left)
    code = right_code(source)
    assert [code[point] % 3 for point in pts] == residues
    assert sum(code) == a * b - d['q']
    displacement = [source[i] - i for i in range(n)]
    assert max(displacement) - min(displacement) <= n
    assert sum(source) == n * (n - 1) // 2

    state = source
    word, changes = [], []

    def perfect(start, direction):
        nonlocal state
        state, change = apply_move(state, start % n, direction)
        assert change == -3
        word.append((start % n, direction))
        changes.append(change)

    for x in chosen:
        X = pts[x]
        y = (x + 1) % m
        Y = pts[y] + (n if x == m - 1 else 0)
        L_count = counts[x]
        R_count = gaps[x] - L_count
        H = hops[x]
        passes = (R_count + H + 1) // 3
        assert 3 * passes == R_count + H + 1 and passes >= 1
        for j in range(H):
            perfect(X - 3 - j, 1)
        for j in range(L_count):
            initial = X + R_count + 1 + j
            for step in range(1, passes + 1):
                perfect(initial - 3 * step, -1)
        following = (-residues[x]) % 3
        for j in range(following):
            initial = Y + 1 + j
            for step in range(1, passes + 1):
                perfect(initial - 3 * step, -1)
    after_blocks = right_code(state)
    core_starts = [(pts[sink] - 2) % n for sink in sorted(sinks)]
    core_cells = {(start + j) % n for start in core_starts for j in range(3)}
    assert len(core_cells) == 3 * len(core_starts)
    assert all(after_blocks[i] % 3 == 0 for i in range(n) if i not in core_cells)
    for sink in sinks:
        point = pts[sink]
        assert after_blocks[(point - 2) % n] == after_blocks[(point - 1) % n] == b
        assert after_blocks[point] % 3 == sinks[sink]
        assert after_blocks[point] <= b
    packets = [i for i in range(n)
               if not core_cells.intersection((i + j) % n for j in range(3))
               and all(after_blocks[(i + j) % n] == 0 for j in range(3))]
    assert packets
    block_moves = len(word)
    expected_waste = 2 * sum(sinks.values())
    if core_starts:
        tail = multi_core_word(state, core_starts, packets[0])
        word.extend(tail['path'])
        changes.extend(tail['changes'])
        assert tail['waste'] == expected_waste
        events = tail['events']
    else:
        tail_word = fast_finish(state)
        assert tail_word is not None
        for start, direction in tail_word:
            perfect(start, direction)
        events = []
    D = (n * n // 4 + 4) // 3
    assert expected_waste <= d['q'] + 3
    assert 3 * len(word) - ell(source) == expected_waste
    assert len(word) <= D and check_path(source, word)
    return dict(source=source, source_code=code, tau=tuple(tau), b=b,
                gaps=tuple(gaps), cut=cut, chosen=chosen, residues=residues,
                sinks=sinks, counts=counts, strings=strings, core_starts=core_starts,
                packet_gap=packet_gap, path=word, changes=changes,
                block_moves=block_moves, core_events=events, moves=len(word),
                waste=expected_waste, q=d['q'], D=D,
                scope='all gaps>=8 with b divisible3 and the stated supply inequalities')
