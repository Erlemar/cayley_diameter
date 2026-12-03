"""Reduced sorting of two ordered streams and exact transfers through freely moving marks."""

import argparse
from collections import deque
from itertools import combinations
import json
from random import Random

from agy_branch.verify_six_site_divisible_gap_selection import apply_word
from verify_six_site_trace_lift import Geometry, edges, project
from wrapped4_general import minimum_lift, outgoing_counts, shifted


G = (3, 4, 5, 0, 1, 2)
P = (1, 0, 3, 2, 5, 4)
PAIR_TO_TRIPLES = (2, 3, 1, -2)
DOUBLE_SOURCE = (2,)
DOUBLE_TARGET_UNDO = (6, -3, 6, -4, 9, 8, 6, 5, 2)


def schedule(n, starts, widths, demands):
    """Return a reduced physical word, or None if this choice of units cannot move."""
    k = len(starts)
    assert k and len(widths) == len(demands) == k
    assert all(w in (1, 3) for w in widths)
    strides = [3 if w == 1 else 1 for w in widths]
    gaps = [(starts[(i+1) % k] + (n if i+1 == k else 0)) - starts[i] - widths[i]
            for i in range(k)]
    assert min(gaps) >= 0
    assert all(d >= 0 and d % step == 0 for d, step in zip(demands, strides))
    assert all(gaps[i]+demands[(i+1) % k]-demands[i] >= 0 for i in range(k))
    remaining = list(demands)
    ready = deque(range(k))
    pending = set(ready)
    word = []
    while ready:
        i = ready.popleft()
        pending.remove(i)
        amount = strides[i]
        if not remaining[i] or gaps[i] < amount:
            continue
        site = starts[i]+demands[i]-remaining[i]
        word.append((site % n+1) * (1 if widths[i] == 1 else -1))
        prev = (i-1) % k
        gaps[i] -= amount
        gaps[prev] += amount
        remaining[i] -= amount
        for j in (i, prev):
            if j not in pending:
                ready.append(j)
                pending.add(j)
    if any(remaining):
        return None
    return word


def has_seed(n, starts, widths, demands):
    """The static necessary and sufficient condition, in the same cyclic chart."""
    single = [i for i, w in enumerate(widths) if w == 1]
    if not any(demands[i] for i in single):
        return bool(n-sum(widths)) or not any(demands)
    for j, first in enumerate(single):
        last = single[(j+1) % len(single)]
        indices = range(first, last if last > first else last+len(starts))
        count = 0
        for k in indices:
            i = k % len(starts)
            after = starts[(i+1) % len(starts)] + (n if i+1 == len(starts) else 0)
            count += after-starts[i]-widths[i]
        if count >= 3:
            return True
    return False


def prescribed_schedule(n, starts, widths, demands, marks, child_word, live_zero):
    """Lift the specified live word, or return None if its event order is infeasible."""
    m = n-len(marks)
    marked = set(marks)
    live = [(live_zero+j) % n for j in range(n) if (live_zero+j) % n not in marked]
    right_atoms = {tuple((s+j) % n for j in range(w)): i for i, (s, w) in enumerate(zip(starts, widths))}
    right = {s for atom in right_atoms for s in atom}
    assert all((s in marked) == (w == 1) for s, w in zip(starts, widths))
    assert all(s not in marked for atom in right_atoms if len(atom) == 3 for s in atom)
    k = len(starts)
    step = [3 if w == 1 else 1 for w in widths]
    successor, degree, visible = {}, {}, [[] for _ in starts]

    def constraint(earlier, later):
        successor[earlier].append(later)
        degree[later] += 1

    for i, (site, d, h) in enumerate(zip(starts, demands, step)):
        left_order = [(site+j) % n for j in range(n) if (site+j) % n not in right]
        for a in range(1, d//h+1):
            event = (i, a)
            successor[event] = []
            degree[event] = 0
            if widths[i] == 3:
                pivot = left_order[(a-1) % len(left_order)]
                if pivot not in marked:
                    visible[i].append((pivot, event))
    for i, a in degree:
        if a > 1:
            constraint((i, a-1), (i, a))
        nxt = (i+1) % k
        gap = starts[nxt]+(n if nxt == 0 else 0)-starts[i]-widths[i]
        required = max(0, (a*step[i]-gap+step[nxt]-1)//step[nxt])
        if required:
            constraint((nxt, required), (i, a))

    used, previous = [0]*k, None
    for move in child_word:
        if move >= 0:
            return None
        s = abs(move)-1
        window = tuple(live[(s+j) % m] for j in range(4))
        i = right_atoms.get(window[:3])
        if i is None or used[i] == len(visible[i]):
            return None
        pivot, event = visible[i][used[i]]
        if pivot != window[3]:
            return None
        used[i] += 1
        if previous is not None:
            constraint(previous, event)
        previous = event
        for j, token in enumerate(window[-1:]+window[:3]):
            live[(s+j) % m] = token
    if any(used[i] != len(visible[i]) for i in range(k)):
        return None
    ready = deque(event for event, d in degree.items() if d == 0)
    word = []
    while ready:
        i, a = ready.popleft()
        s = starts[i]+(a-1)*step[i]
        word.append((s % n+1) * (1 if widths[i] == 1 else -1))
        for next_event in successor[i, a]:
            degree[next_event] -= 1
            if degree[next_event] == 0:
                ready.append(next_event)
    return word if len(word) == len(degree) else None


def projected_child(n, marks, zero, word):
    """At a completed parent letter record its complete projected child letter, if present."""
    m = n-len(marks)
    geometry = Geometry(tuple(marks), zero)
    child = []
    for move in word:
        geometry, trace = project(n, geometry, move)
        if trace:
            assert len(trace) == 3
            start = trace[0] if move > 0 else trace[2]
            assert trace == edges(m, start, 1 if move > 0 else -1)
            child.append((start+1) * (1 if move > 0 else -1))
    return child, geometry


def make_instance(gap_blocks, right_marks=(3, 4, 5), combine_pairs=True):
    """Six fixed sites separated by lists of G- and P-blocks, followed by the half-turn."""
    assert len(gap_blocks) == 6 and len(set(right_marks)) == 3
    marks, local, initial_moves, final_pieces = [], [], [], []
    starts, widths, deltas = [], [], []
    for j, blocks in enumerate(gap_blocks):
        site = len(local)
        marks.append(site)
        local.append(site)
        if j in right_marks:
            starts.append(site)
            widths.append(1)
            deltas.append(0)
        cursor = 0
        while cursor < len(blocks):
            site = len(local)
            block = blocks[cursor]
            assert block in ('G', 'P')
            if combine_pairs and blocks[cursor:cursor+2] == 'PP':
                local.extend(site+6*k+x for k in range(2) for x in P)
                initial_moves.append(site+DOUBLE_SOURCE[0])
                final_pieces.append((site, DOUBLE_TARGET_UNDO))
                starts.extend((site+4, site+9))
                widths.extend((3, 3))
                deltas.extend((-4, -6))
                cursor += 2
                continue
            sigma = G if block == 'G' else P
            local.extend(site+x for x in sigma)
            if block == 'P':
                initial_moves.extend(site+abs(v) if v > 0 else -(site+abs(v)) for v in PAIR_TO_TRIPLES)
            starts.append(site+3)
            widths.append(3)
            deltas.append(-3)
            cursor += 1
    n = len(local)
    t = n//2
    board = [(v+t) % n for v in local]
    demands = [t+delta for delta in deltas]
    assert has_seed(n, starts, widths, demands)
    middle = schedule(n, starts, widths, demands)
    assert middle is not None
    suffix = [move for site, piece in final_pieces for move in shifted(piece, site+t, n)]
    word = initial_moves + middle + suffix
    assert apply_word(board, word) == list(range(n))
    live = [s for s in range(n) if s not in set(marks)]
    m = len(live)
    child, final = projected_child(n, marks, live[0], word)
    if not initial_moves:
        alternate = prescribed_schedule(n, starts, widths, demands, marks, child, live[0])
        assert alternate is not None
        assert projected_child(n, marks, live[0], alternate) == (child, final)
        assert apply_word(board, alternate) == list(range(n))
    index = {site: i for i, site in enumerate(live)}
    child_board = [(index[local[i]] + t-3) % m for i in live]
    assert final.zero == (live[-(t-3) % m]+t) % n
    assert final.marks == tuple((s+t) % n for s in marks)
    assert apply_word(child_board, child) == list(range(m))
    assert len(word)-len(child) == n-3
    g_count = sum(blocks.count('G') for blocks in gap_blocks)
    p_count = sum(blocks.count('P') for blocks in gap_blocks)
    assert len(word) == t*t//3 - 3*g_count + p_count-2*len(final_pieces)
    assert sum(outgoing_counts(minimum_lift(board))) == t*t-9*g_count-3*p_count
    return dict(n=n, m=m, board=board, mark_sites=marks,
                mark_displacements=[t if k in right_marks else -t for k in range(6)],
                source_live_zero=live[0], target_live_zero=final.zero, target_mark_sites=list(final.marks),
                child_board=child_board, child_word=child, parent_word=word)


def wave_child(q):
    """A complete reduced child word that visits every consecutive pair except the seam."""
    k, m, demand = 6*q, 36*q, 18*q-3
    order = [(3*q-1+j) % k for j in range(k)]
    gaps, done, word = [3]*k, [0]*k, []

    def fire(i):
        assert gaps[i] and done[i] < demand
        word.append(-((6*i+3+done[i]) % m+1))
        done[i] += 1
        gaps[i] -= 1
        gaps[(i-1) % k] += 1

    for _ in range(3):
        fire(order[0])
    for prev, curr in zip(order, order[1:]):
        fire(curr)
        fire(prev)
        fire(curr)
        fire(curr)
    while min(done) < demand:
        i = next(i for i in range(k) if done[i] < demand and gaps[i])
        fire(i)
    return word


def check_physical_prefix(data, prefix, wanted):
    """Search all reduced parent turns in the specified lift through a given visible prefix."""
    n, m = data['n'], data['m']
    marked = dict(zip(data['mark_sites'], data['mark_displacements']))
    t = n//2
    lift = tuple(i+marked[i] if i in marked else
                 i+((data['board'][i]-i+t) % n-t) for i in range(n))
    original = {v % n: i for i, v in enumerate(lift)}
    live = [i for i in range(n) if i not in marked]
    pairs = []
    for move in prefix:
        for i in edges(m, abs(move)-1, move):
            j = (i+1) % m
            pairs.append(frozenset((live[i], live[j])))
            live[i], live[j] = live[j], live[i]
    # The final physical turn may extend two exchanges beyond the requested prefix.
    assert len(pairs) >= wanted+2
    work, seen, best = [(lift, 0)], {(lift, 0)}, 0
    while work:
        board, reached = work.pop()
        for i in range(n):
            window = [board[(i+j) % n]+((i+j)//n)*n for j in range(4)]
            for sign in (-1, 1):
                pivot = window[0] if sign == 1 else window[3]
                if pivot != (max(window) if sign == 1 else min(window)):
                    continue
                label = original[pivot % n]
                others = window[1:] if sign == 1 else window[2::-1]
                visible = [frozenset((label, original[v % n])) for v in others
                           if label not in marked and original[v % n] not in marked]
                pos = reached+len(visible)
                if visible != pairs[reached:pos]:
                    continue
                best = max(best, pos)
                if best >= wanted:
                    return len(seen), best
                changed = list(board)
                rotated = window[1:]+window[:1] if sign == 1 else window[-1:]+window[:-1]
                for j, v in enumerate(rotated):
                    changed[(i+j) % n] = v-((i+j)//n)*n
                state = tuple(changed), pos
                if state not in seen:
                    seen.add(state)
                    work.append(state)
    return len(seen), best


def check_all_42_windings():
    """A period-six live shift conjugates to a period-seven parent shift and permutes these sign sets."""
    prefix = wave_child(1)[:25]
    cases = {}
    for right in combinations(range(6), 3):
        data = make_instance(['G']*6, right)
        count, best = check_physical_prefix(data, prefix, 72)
        cases[''.join(map(str, right))] = dict(states=count, maximum_matched_swaps=best)
    maxima = [x['maximum_matched_swaps'] for x in cases.values()]
    assert {m: maxima.count(m) for m in set(maxima)} == {14: 9, 26: 7, 38: 3, 50: 1}
    assert sum(x['states'] for x in cases.values()) == 6900
    return cases


def check_guard_correction():
    """Exact six-slot colored charts with the leading exterior guard at the source."""
    def prices(r, s, lead):
        start = (lead, lead+1+r, lead+2+r+s)
        queue, dist, gathered = deque([start]), {start: 0}, {}
        while queue:
            pos = queue.popleft()
            if max(pos)-min(pos) == 2:
                gathered[min(pos), tuple(sorted(range(3), key=pos.__getitem__))] = dist[pos]
            for i in range(3):
                for sign in (-1, 1):
                    nxt = tuple(i+(p-i-sign) % 4 if i <= p < i+4 else p for p in pos)
                    if nxt not in dist:
                        dist[nxt] = dist[pos]+1
                        queue.append(nxt)
        assert len(dist) == 120
        return gathered

    for r, s in ((0, 2), (2, 0)):
        costs = []
        for d in (3, 4, 5):
            variants = []
            for (ps, order), u in prices(r, s, 1).items():
                for (pt, other), v in prices(r, s, 0).items():
                    if order == other:
                        delta = ps-1+r+s-pt
                        variants.append(u+v+delta-r-s+2*max(0, 3-d-delta))
            costs.append(min(variants))
        assert costs == [2, 1, 1]


def check_rotations():
    rng, tested = Random(1072), 0
    for n in range(6, 31):
        for b in range(1, n):
            a = n-b
            if b % 3:
                continue
            for g in range(min(a, b)//3+1):
                # Disperse complete blocks among free sites before selecting the singletons.
                pieces = [G]*g+[(0,)]*(n-6*g)
                rng.shuffle(pieces)
                fixed, groups, local = [], [], []
                for piece in pieces:
                    site = len(local)
                    local.extend(site+x for x in piece)
                    if len(piece) == 1:
                        fixed.append(site)
                    else:
                        groups.append((site+3, 3, b-3))
                choose = rng.sample(fixed, a-3*g) if g else fixed[b:]
                groups += [(i, 1, b) for i in choose]
                starts, widths, demand = zip(*sorted(groups))
                board = [(x+b) % n for x in local]
                word = schedule(n, starts, widths, demand)
                assert word is not None and len(word) == (a*b-9*g)//3
                assert apply_word(board, word) == list(range(n))
                assert sum(outgoing_counts(minimum_lift(board))) == 3*len(word)
                tested += 1
    return tested


def crossing_chains(lift):
    """Rows and columns of the inversion diagram for a minimum winding with two streams."""
    n = len(lift)
    displacements = [x-i for i, x in enumerate(lift)]
    assert max(displacements)-min(displacements) <= n
    rows, cols = [[] for _ in lift], [[] for _ in lift]
    for i, value in enumerate(lift):
        for j in range(i+1, i+n):
            l = j % n
            if value > lift[l]+j-l:
                assert displacements[i] > 0 > displacements[l]
                cell = (i, l)
                rows[i].append(cell)
                cols[l].append((i-(j-l), cell))
    return [row for row in rows if row]+[
        [cell for _, cell in sorted(col, reverse=True)] for col in cols if col]


def bar_order(chains, bars, visible=None):
    """Validate a proposed partition of all crossings and recover a legal physical order."""
    cells = {c for chain in chains for c in chain}
    possible = {tuple(chain[j:j+3]) for chain in chains for j in range(len(chain)-2)}
    owner = {c: i for i, bar in enumerate(bars) for c in bar}
    if set(owner) != cells or len(cells) != 3*len(bars) or any(b not in possible for b in bars):
        return None
    after, degree = [set() for _ in bars], [0]*len(bars)
    orders = list(chains)
    if visible is not None:
        if len(set(visible)) != len(visible) or any(c not in owner for c in visible):
            return None
        orders.append(visible)
    for chain in orders:
        for a, b in zip(chain, chain[1:]):
            i, j = owner[a], owner[b]
            if i == j:
                if bars[i].index(a) >= bars[i].index(b):
                    return None
            elif j not in after[i]:
                after[i].add(j)
                degree[j] += 1
    order = []
    ready = deque(i for i, d in enumerate(degree) if not d)
    while ready:
        i = ready.popleft()
        order.append(bars[i])
        for j in after[i]:
            degree[j] -= 1
            if not degree[j]:
                ready.append(j)
    return order if len(order) == len(bars) else None


def physical_bars(lift, word):
    """Extract every labeled inversion triple from a proposed reduced physical word."""
    n = len(lift)
    tokens = list(range(n))
    bars = []
    for move in word:
        bar = []
        for i in edges(n, abs(move)-1, move):
            j = (i+1) % n
            bar.append((tokens[i], tokens[j]))
            tokens[i], tokens[j] = tokens[j], tokens[i]
        bars.append(tuple(bar))
    return bars


def replay_bars(lift, bars):
    n = len(lift)
    tokens, word = list(range(n)), []
    for bar in bars:
        r, l = bar[0]
        i = tokens.index(r)
        move = i+1 if bar[1][0] == r else -((i-2) % n+1)
        for (r, l), j in zip(bar, edges(n, abs(move)-1, move)):
            k = (j+1) % n
            assert (tokens[j], tokens[k]) == (r, l)
            tokens[j], tokens[k] = l, r
        word.append(move)
    assert apply_word([x % n for x in lift], word) == list(range(n))
    return word


def check_bar_order(data):
    n, t = data['n'], data['n']//2
    marked = dict(zip(data['mark_sites'], data['mark_displacements']))
    lift = tuple(i+marked[i] if i in marked else
                 i+((data['board'][i]-i+t) % n-t) for i in range(n))
    chains = crossing_chains(lift)
    bars = physical_bars(lift, data['parent_word'])
    live = [i for i in range(n) if i not in marked]

    def child_cells(child):
        triples = physical_bars(data['child_board'], child)
        return [(live[i], live[j]) for group in triples for i, j in group]

    for trace in (None, child_cells(data['child_word'])):
        ordered = bar_order(chains, bars, trace)
        assert ordered is not None
        word = replay_bars(lift, ordered)
        if trace is not None:
            assert projected_child(n, data['mark_sites'], live[0], word)[0] == data['child_word']
    assert bar_order(chains, bars, child_cells(wave_child((n-6)//36))) is None


def check_scheduling():
    rng = Random(1067)
    tested = stalled = 0
    for _ in range(1900):
        k = rng.randint(1, 11)
        widths = rng.choices((1, 3), k=k)
        gaps = [rng.randrange(5) for _ in range(k)]
        starts, n = [], 0
        for w, gap in zip(widths, gaps):
            starts.append(n)
            n += w+gap
        if n < 4:
            continue
        # Preserve the cyclic order of the target intervals. A uniform winding
        # exercises circuits where all atoms are active at the same time.
        d = [3*rng.randrange(3) for _ in range(k)] if rng.randrange(2) else [3*rng.randrange(1, 5)]*k
        if any(gaps[i]+d[(i+1) % k]-d[i] < 0 for i in range(k)):
            continue
        feasible = has_seed(n, starts, widths, d)
        w = schedule(n, starts, widths, d)
        assert (w is not None) == feasible
        if feasible:
            assert len(w) == sum(x//(3 if width == 1 else 1) for x, width in zip(d, widths))
            slots = apply_word(list(range(n)), w)
            for site, width, jump in zip(starts, widths, d):
                for j in range(width):
                    assert slots[(site+j+jump) % n] == site+j
        else:
            stalled += 1
        tested += 1
    return tested, stalled


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--claude-witness', action='store_true', help='print the complete 42-site trace as JSON')
    args = parser.parse_args()
    if args.claude_witness:
        data = make_instance(['G']*6)
        data['wave_child_word'] = wave_child(1)
        data['wave_prefix_replay'] = dict(winding='mark_displacements', live_zero=1,
                                          states=256, maximum_matched_swaps=14, requested_swaps=15)
        data['all_minimum_windings'] = dict(requested_swaps=72, child_letters_with_lookahead=25,
                                            cases_by_indices_of_positive_marks=check_all_42_windings())
        print(json.dumps(data, indent=2))
        return
    assert tuple(apply_word(P, PAIR_TO_TRIPLES)) == G
    sample = (*P, *(6+x for x in P))
    middle_local = (6, 7, 8, 9, 0, 1, 2, 10, 11, 3, 4, 5)
    target_map = apply_word(range(12), [-v for v in reversed(DOUBLE_TARGET_UNDO)])
    assert apply_word(sample, DOUBLE_SOURCE) == [target_map[v] for v in middle_local]
    print('Cyclic scheduling criteria checked (total, blocked):', check_scheduling())
    print('Off-center and central minimum distances replayed:', check_rotations())
    check_guard_correction()
    print('Six-slot exterior-guard minima at travel 3, 4, 5 are 2, 1, 1 in both charts')
    check_all_42_windings()
    print('42-site wave, all 20 minimum windings: 6900 states; maxima 14 (9), 26 (7), 38 (3), 50 (1)')
    for q in (1, 2, 5):
        b = make_instance(['G'*q]*6)
        h = make_instance([('G'*q+'P'*q) if i % 2 == 0 else ('P'*q+'G'*q) for i in range(6)])
        assert len(b['parent_word']) == 108*q*q+18*q+3
        assert len(h['parent_word']) == 432*q*q+54*q+3+6*(q % 2)
        wave = wave_child(q)
        assert len(wave) == len(b['child_word'])
        assert apply_word(b['child_board'], wave) == list(range(b['m']))
        if q == 1:
            assert wave[:6] == [-16, -17, -18, -22, -19, -23]
            assert check_physical_prefix(b, wave[:6], 15) == (256, 14)
            print('42-site wave in its stated winding and chart: 256 states, at most 14 of 15 live swaps')
        check_bar_order(b)
        print(f'q={q} cyclic crossing certificates passed with the labeled child order')
        print(f"q={q}  original six marks, child to parent: B {len(b['child_word'])} to {len(b['parent_word'])},"
              f" H {len(h['child_word'])} to {len(h['parent_word'])}")
    count = 0
    for gaps in (('G',)*6, ('GP','PG')*3, ('','PP','G','','PPG','G'), ('GP','','','','','')):
        for marked in combinations(range(6), 3):
            make_instance(gaps, marked)
            count += 1
    print(f'{count} labeled transfers with all 20 assignments checked in four layouts')


if __name__ == '__main__':
    main()
