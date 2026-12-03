"""Lift a prescribed list of live adjacent crossings through several distinguished labels."""

import argparse
from collections import deque
from dataclasses import dataclass
from operator import itemgetter
from random import Random

from verify_six_site_extremal_reduction import rotate
from wrapped4_runs import rectangle


@dataclass(frozen=True)
class Geometry:
    marks: tuple
    zero: int


def live_slots(n, geometry):
    marked = set(geometry.marks)
    return [(geometry.zero + i) % n for i in range(n)
            if (geometry.zero + i) % n not in marked]


def edges(n, start, sign):
    offsets = (0, 1, 2) if sign > 0 else (2, 1, 0)
    return tuple((start + k) % n for k in offsets)


def project(n, geometry, move):
    """Transport the mark identities, the live origin and the ordered live crossings."""
    marks = list(geometry.marks)
    mark_at = {s: i for i, s in enumerate(marks)}
    live = live_slots(n, geometry)
    live_at = {s: i for i, s in enumerate(live)}
    trace = []
    for left in edges(n, abs(move) - 1, move):
        right = (left + 1) % n
        a, b = mark_at.get(left), mark_at.get(right)
        if a is None and b is None:
            trace.append(live_at[left])
        elif a is not None and b is not None:
            marks[a], marks[b] = right, left
            mark_at[left], mark_at[right] = b, a
        else:
            src, dst = (left, right) if a is not None else (right, left)
            label = mark_at.pop(src)
            j = live_at.pop(dst)
            marks[label], mark_at[dst] = dst, label
            live[j], live_at[src] = src, j
    return Geometry(tuple(marks), live[0]), tuple(trace)


def project_word(n, geometry, word):
    trace = []
    for move in word:
        geometry, consumed = project(n, geometry, move)
        trace.extend(consumed)
    return geometry, tuple(trace)


def shortest_lift(n, initial, final, trace, budget):
    """Shortest lift within budget having exactly this live trace. Intended for short witnesses."""
    trace = tuple(trace)
    seed = (0, initial)
    queue = deque([(seed, 0)])
    predecessor = {seed: None}
    while queue:
        state, depth = queue.popleft()
        index, geometry = state
        if index == len(trace) and geometry == final:
            word = []
            while predecessor[state] is not None:
                state, move = predecessor[state]
                word.append(move)
            return tuple(reversed(word))
        if depth >= budget or len(trace) - index > 3 * (budget - depth):
            continue
        for start in range(n):
            for move in (start + 1, -start - 1):
                after, part = project(n, geometry, move)
                end = index + len(part)
                if part != trace[index:end]:
                    continue
                new = (end, after)
                if new not in predecessor:
                    predecessor[new] = (state, move)
                    queue.append((new, depth + 1))
    return None


def check_joint_rotations():
    count = total = 0
    for a in range(5, 16):
        for b in range(5, 17):
            n, m = a + b, a + b - 6
            initial = Geometry(tuple(range(a - 3, a + 3)), 0)
            final = Geometry((n-3, n-2, n-1, 0, 1, 2), 3)
            child = rectangle(a - 3, b - 3, 0)
            prepare = rectangle(a, 3, 0) + rectangle(3, b - 3, a)
            geometry, empty = project_word(n, initial, prepare)
            assert geometry == final and empty == () and len(prepare) == n - 3
            word = prepare + rectangle(a - 3, b - 3, 3)
            goal, trace = project_word(n, initial, word)
            expected = tuple(j for move in child for j in edges(m, abs(move) - 1, move))
            assert goal == final and trace == expected
            board = [(i + b) % n for i in range(n)]
            for move in word:
                rotate(board, abs(move) - 1, 4, 1 if move > 0 else -1)
            assert board == list(range(n))
            assert len(word) == len(child) + n - 3 == a*b//3 + a*b%3
            count += 1
            total += len(word)
    print("Joint six-label lifts attaining the adjacent/parity lower bound:", count,
          "rotations,", total, "physical turns")


def check_two_cuts():
    rng = Random(1054)
    checked = 0
    for m in range(5, 19):
        n = m + 6
        for a in range(m + 1):
            b = m - a
            live = [i if i < a else i + 6 for i in range(m)]
            # A prefix window may use the physical seam but cannot cross the six marks.
            allowed = [j for j in range(m)
                       if all((j + k) % m != (a - 1) % m for k in range(3))]
            prefix = [rng.choice((-1, 1)) * (j + 1) for j in allowed]
            suffix = [rng.choice((-1, 1)) * (j + 1) for j in range(m - 3)]
            child = prefix + suffix
            order = list(range(3, n - 3))
            for move in reversed(child):
                rotate(order, abs(move) - 1, 4, -1 if move > 0 else 1)
            board = order[:a] + list(range(n - 3, n)) + [0, 1, 2] + order[a:]
            word = [(1 if v > 0 else -1) * (live[abs(v) - 1] + 1) for v in prefix]
            word.extend(rectangle(a + 3, 3, 0))
            word.extend(rectangle(3, b, a + 3))
            word.extend((1 if v > 0 else -1) * (abs(v) + 3) for v in suffix)
            for move in word:
                rotate(board, abs(move) - 1, 4, 1 if move > 0 else -1)
            assert board == list(range(n)) and len(word) == len(child) + n - 3
            start = Geometry(tuple(range(a, a + 6)), live[0])
            end = Geometry((n-3, n-2, n-1, 0, 1, 2), 3)
            trace = tuple(j for move in child for j in edges(m, abs(move) - 1, move))
            assert project_word(n, start, word) == (end, trace)
            checked += 1
    print("Two-cut physical word lifts with nonempty prefixes and suffixes:", checked)


def ride_word(n, geometry, packet_lengths, child_word):
    """Lift child turns with ordered packets of lengths divisible by three in the live gaps."""
    groups = []
    offset = 0
    for length in packet_lengths:
        if length <= 0 or length % 3:
            raise ValueError("Each packet must contain a positive multiple of three labels.")
        groups.append(range(offset, offset + length))
        offset += length
    if offset != len(geometry.marks) or n - offset < 4:
        raise ValueError("Packets must cover the marks and leave four live sites.")
    m = n - offset
    starts = [geometry.marks[group.start] for group in groups]
    for group, start in zip(groups, starts):
        assert all(geometry.marks[k] == (start + k - group.start) % n for k in group)
    live = live_slots(n, geometry)
    def gap_after(start, slots):
        return min(range(m), key=lambda j: (slots[j] - start) % n)
    gaps = [gap_after(start, live) for start in starts]
    passes = [0] * len(groups)
    drift = [0] * len(groups)
    word = []
    for move in child_word:
        j = abs(move) - 1
        assert 0 <= j < m
        sign = 1 if move > 0 else -1
        inside = [i for i, g in enumerate(gaps) if 1 <= (g - j) % m <= 3]
        jumps = 1 + sum(packet_lengths[i] // 3 for i in inside)
        first = live[j] if sign > 0 else live[(j + 3) % m] - 3
        segment = [sign * (1 + (first + 3*sign*h) % n) for h in range(jumps)]
        geometry, trace = project_word(n, geometry, segment)
        assert trace == edges(m, j, sign)
        word.extend(segment)
        for i in inside:
            gaps[i] = (gaps[i] - sign) % m
            passes[i] += 1
            drift[i] -= sign
        live = live_slots(n, geometry)
        for i, group in enumerate(groups):
            start = (starts[i] + drift[i]) % n
            assert all(geometry.marks[k] == (start + k - group.start) % n for k in group)
            assert gap_after(start, live) == gaps[i]
    return tuple(word), geometry, tuple(passes), tuple(drift)


def check_riding_packets():
    rng = Random(1055)
    checked = 0
    for m in (4, 7, 11):
        for g in range(m):
            for h in range(m):
                lengths = (3, 3 if (g + h) % 2 else 6)
                n = m + sum(lengths)
                live, marks = [], [[], []]
                position = rng.randrange(n)
                for j in range(m):
                    for i, gap in enumerate((g,h)):
                        if j == gap:
                            marks[i] = [(position + k) % n for k in range(lengths[i])]
                            position += lengths[i]
                    live.append(position % n)
                    position += 1
                initial = Geometry(tuple(marks[0] + marks[1]), live[0])
                child_word = [rng.choice((-1, 1)) * rng.randint(1, m) for _ in range(12)]
                lifted, final, passes, drift = ride_word(n, initial, lengths, child_word)
                assert len(lifted) == len(child_word) + sum(
                    count * (length // 3) for count, length in zip(passes, lengths))
                assert all(count >= abs(d) and (count - d) % 2 == 0
                           for count, d in zip(passes, drift))
                full = list(range(n))
                remaining = [full[s] for s in live]
                for v in child_word:
                    rotate(remaining, abs(v) - 1, 4, 1 if v > 0 else -1)
                for v in lifted:
                    rotate(full, abs(v) - 1, 4, 1 if v > 0 else -1)
                assert [full[s] for s in live_slots(n, final)] == remaining
                assert [full[s] for s in final.marks] == list(initial.marks)
                checked += 1
    print("Moving packets in separate or coincident gaps, with literal word replays:", checked)


def single_packet_actions(n):
    """Weighted physical position permutations with an ordered triple at each macro boundary."""
    actions = [dict() for _ in range(n)]
    for start in range(n):
        packet = tuple((start + i) % n for i in range(3))
        initial = Geometry(packet, (start + 3) % n)
        # Either neighboring token can pass the triple without moving another live token.
        words = [(1 + (start - 1) % n,), (-1 - start,)]
        for j in range(n - 3):
            for sign in (-1, 1):
                lifted, _, _, _ = ride_word(n, initial, (3,), [sign * (j + 1)])
                words.append(lifted)
        for word in words:
            order = list(range(n))
            for move in word:
                rotate(order, abs(move) - 1, 4, 1 if move > 0 else -1)
            end = order.index(start)
            assert all(order[(end + i) % n] == packet[i] for i in range(3))
            inverse = tuple(order.index(j) for j in range(n))
            actions[start][end, tuple(order)] = len(word)
            actions[end][start, inverse] = len(word)
    return [[(end, price, itemgetter(*order)) for (end, order), price in row.items()]
            for row in actions]


def packet_ball(actions, seed, start, radius):
    distance = {seed: 0}
    levels = [[] for _ in range(radius + 1)]
    levels[0].append((seed, start))
    for depth, states in enumerate(levels):
        for board, site in states:
            if distance[board] != depth:
                continue
            for end, price, permute in actions[site]:
                cost = depth + price
                if cost > radius:
                    continue
                after = permute(board)
                if cost < distance.get(after, radius + 1):
                    distance[after] = cost
                    levels[cost].append((after, end))
    return distance


def check_claude_witness():
    board = (6, 7, 11, 10, 9, 8, 0, 1, 2, 3, 4, 5)
    actions = single_packet_actions(len(board))
    assert max(price for row in actions for _, price, _ in row) == 2
    left = packet_ball(actions, tuple(range(len(board))), 0, 7)
    right = packet_ball(actions, board, 6, 7)
    # Every path of cost at most 13 has a macro boundary within seven of both ends.
    joined = min(depth + right[x] for x, depth in left.items() if x in right)
    assert len(left) == len(right) == 957436 and joined == 14
    print("Claude's 12-site prescribed triple:", len(left), "boards in each radius-seven ball,",
          "exact macro cost", joined)


def check_geometry():
    rng = Random(1053)
    checked = 0
    widths = set()
    for n in (11, 17, 24):
        for _ in range(16):
            markers = tuple(rng.sample(range(n), 6))
            zero = rng.choice([s for s in range(n) if s not in markers])
            geometry = Geometry(markers, zero)
            live = live_slots(n, geometry)
            for start in range(n):
                for move in (start + 1, -start - 1):
                    after, trace = project(n, geometry, move)
                    full = list(range(n))
                    rotate(full, start, 4, 1 if move > 0 else -1)
                    assert after.marks == tuple(full.index(a) for a in markers)
                    labels = live.copy()
                    for j in trace:
                        k = (j + 1) % len(labels)
                        labels[j], labels[k] = labels[k], labels[j]
                    assert [full[s] for s in live_slots(n, after)] == labels
                    widths.add(len(trace))
                    checked += 1
    assert widths == {0, 1, 2, 3}
    print("Label-by-label checks of simultaneous projection:", checked, "physical turns")

    # Literal unrestricted distance through depth two provides an independent
    # lower bound, including fixtures where no one-move lift can possibly exist.
    n = 11
    base = Geometry((0, 2, 4, 6, 8, 10), 1)
    one_move_boards = {tuple(range(n))}
    for i in range(n):
        for sign in (-1, 1):
            state = list(range(n))
            rotate(state, i, 4, sign)
            one_move_boards.add(tuple(state))
    checked = 0
    for word in ((1, 5), (-2, 4), (7, 1), (-8, -2), (3, -6), (11, -6)):
        state = list(range(n))
        for move in word:
            rotate(state, abs(move) - 1, 4, 1 if move > 0 else -1)
        assert tuple(state) not in one_move_boards
        final, trace = project_word(n, base, word)
        assert shortest_lift(n, base, final, trace, 1) is None
        found = shortest_lift(n, base, final, trace, 2)
        assert found is not None and len(found) == 2
        assert project_word(n, base, found) == (final, trace)
        checked += 1
    print("Exact shortest-lift decisions against literal physical lower bounds:", checked)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-claude-witness", action="store_true",
                        help="independently check the exact restricted cost of Claude's 12-site example")
    options = parser.parse_args()
    check_geometry()
    check_joint_rotations()
    check_two_cuts()
    check_riding_packets()
    if options.check_claude_witness:
        check_claude_witness()
