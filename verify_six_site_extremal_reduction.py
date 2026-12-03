"""Check extremal six-label deletion, word lifting, and its four-cycle obstruction."""

from collections import deque
from dataclasses import dataclass
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts, target
from wrapped4_two_ended import adjacent_certificate


def displacements(w):
    return [value - i for i, value in enumerate(w)]


def delete(w, site):
    """Use the deleted wire as origin and retain the physical phase of the other wires."""
    n = len(w)
    marker_target = w[site]
    result = []
    for r in range(1, n):
        value = target(w, site + r)
        result.append(value - site - 1 - (value - marker_target) // n)
    return tuple(result)


@dataclass(frozen=True)
class Erasure:
    parent: tuple
    site: int
    direction: int

    @property
    def travel(self):
        return self.parent[self.site] - self.site


def reduce_pairs(w, pairs=3, *, first=-1, rng=None):
    if 2 * pairs >= len(w) or first not in (-1, 1):
        raise ValueError("Leave at least one wire and choose an extremal direction.")
    w = tuple(w)
    history = []
    for _ in range(pairs):
        n = len(w)
        removed = 0
        for direction in (first, -first):
            d = displacements(w)
            extreme = min(d) if direction < 0 else max(d)
            choices = [i for i, value in enumerate(d) if value == extreme]
            site = rng.choice(choices) if rng is not None else choices[0]
            history.append(Erasure(w, site, direction))
            removed += abs(extreme)
            w = delete(w, site)
        assert removed <= n - 1
    return w, history


def correcting_swap(w, site):
    """One adjacent descent in the affine permutation, including the cyclic boundary."""
    n = len(w)
    site %= n
    other = (site + 1) % n
    lap = n if other == 0 else 0
    left, right = w[site], w[other] + lap
    assert left > right
    w[site], w[other] = right, left - lap


def adjacent_word(w, rng):
    work = list(w)
    word = []
    while True:
        descents = [i for i, value in enumerate(work) if value > target(work, i + 1)]
        if not descents:
            break
        site = rng.choice(descents)
        correcting_swap(work, site)
        word.append(site)
    assert work == list(range(len(w)))
    return word


def live_site(j, cut, m):
    """Physical coordinate of live index j relative to the original marker site."""
    return j + (j - cut) // m + 1


def restore_adjacent(erasure, child_word):
    """Lift any reduced word for the inherited affine child, retaining its live swaps."""
    w = list(erasure.parent)
    s, direction = erasure.site, erasure.direction
    n, m = len(w), len(w) - 1
    cut = 0
    word = []

    def emit(site):
        correcting_swap(w, site)
        word.append(site % n)

    def move_marker():
        nonlocal cut
        emit(s + cut - (direction < 0))
        cut += direction

    for j in child_word:
        if (cut - j) % m == 1:
            move_marker()
        emit(s + live_site(j, cut, m))
    while cut != erasure.travel:
        assert direction * (erasure.travel - cut) > 0
        move_marker()
    assert w == list(range(n))
    assert len(word) - len(child_word) == abs(erasure.travel)
    return word


def circular_distances(n):
    identity = tuple(range(n))
    distances = {identity: 0}
    queue = deque([identity])
    while queue:
        state = queue.popleft()
        for i in range(n):
            j = (i + 1) % n
            other = list(state)
            other[i], other[j] = other[j], other[i]
            other = tuple(other)
            if other not in distances:
                distances[other] = distances[state] + 1
                queue.append(other)
    return distances


def check_adjacent():
    previous = circular_distances(2)
    boards = erasures = 0
    for n in range(3, 8):
        current = circular_distances(n)
        for p, length in current.items():
            w = minimum_lift(p)
            d = displacements(w)
            for site, value in enumerate(d):
                if value not in (min(d), max(d)):
                    continue
                child = delete(w, site)
                c = displacements(child)
                assert sum(c) == 0 and max(c) - min(c) <= n - 1
                assert previous[tuple(x % (n - 1) for x in child)] == length - abs(value)
                for first in (-1, 1):
                    if value != (min(d) if first < 0 else max(d)):
                        continue
                    second = max(c) if first < 0 else min(c)
                    tight = abs(value) + abs(second) == n - 1
                    assert tight == (max(d) - min(d) == n)
                    if tight:
                        for j, second_value in enumerate(c):
                            if second_value == second:
                                source = (site + 1 + j) % n
                                assert (d[source] - value) % n == 0
                erasures += 1
            boards += 1
        previous = current
    print("Independent wrapped adjacent-swap BFS:", boards, "boards,", erasures, "erasures")

    rng = Random(1050)
    words = total_swaps = 0
    for n in range(9, 47):
        for orientation in (-1, 1):
            for _ in range(3):
                p = list(range(n))
                rng.shuffle(p)
                w = minimum_lift(p)
                v, history = reduce_pairs(w, first=orientation, rng=rng)
                lost = sum(abs(step.travel) for step in history)
                assert sum(outgoing_counts(w)) - sum(outgoing_counts(v)) == lost <= 3 * (n - 3)
                word = adjacent_word(v, rng)
                for step in reversed(history):
                    word = restore_adjacent(step, word)
                words += 1
                total_swaps += len(word)
    print("Reinserted all six wires into", words, "child words:", total_swaps, "correcting swaps")


def check_tight_chains():
    """Full quanta of adjacent loss delete one fixed point of each winding."""
    rng = Random(1051)
    tight = other = 0
    for n in range(12, 57):
        for _ in range(20):
            relative = list(range(n))
            subset = rng.sample(range(n), rng.randrange(n + 1))
            shuffled = subset.copy()
            rng.shuffle(shuffled)
            for i, x in zip(subset, shuffled):
                relative[i] = x
            phase = rng.randrange(n)
            p = tuple((x + phase) % n for x in relative)
            w = minimum_lift(p)
            d = displacements(w)
            lo, hi = min(d), max(d)
            child, history = reduce_pairs(w, first=rng.choice((-1, 1)), rng=rng)
            selected = list(range(n))
            erased = []
            for step in history:
                i = step.site
                erased.append(selected[i])
                selected = selected[i+1:] + selected[:i]
            saturated = sum(abs(step.travel) for step in history) == 3 * (n - 3)
            assert saturated == (hi-lo == n and min(d.count(lo), d.count(hi)) >= 3)
            if saturated:
                assert all((p[i] - i - hi) % n == 0 for i in erased)
                # Compare the restricted relative permutation in the live cyclic order.
                index = {x: j for j, x in enumerate(selected)}
                expected = tuple((index[(p[i] - hi) % n] + hi - 3) % (n - 6)
                                 for i in selected)
                assert tuple(x % (n - 6) for x in child) == expected
                tight += 1
            else:
                other += 1
    assert tight and other
    print("Equality classification and physical child phase:", tight, "tight cases,", other, "with slack")


def check_prescribed_cuts():
    rng = Random(1054)
    tested = 0
    for n in range(9, 39):
        for b in {3, n // 2, n - 3}:
            p = list(range(n))
            rng.shuffle(p)
            original = sum(map(len, adjacent_certificate(p, b)))
            selected = set(sorted(range(n), key=lambda i: p[i] - i, reverse=True)[:b])
            charge = 0
            for _ in range(3):
                cut = min(p[i] - i for i in selected)
                # The tie at the boundary can be resolved on either band.
                x = next(i for i in sorted(selected) if p[i] - i == cut)
                charge += len(p) - len(selected) - cut
                value = p.pop(x)
                p = [v - (v > value) for v in p]
                selected = {i - (i > x) for i in selected if i != x}
                r = max(p[i] - i for i in range(len(p)) if i not in selected)
                assert r <= cut
                x = next(i for i in range(len(p)) if i not in selected and p[i] - i == r)
                charge += len(selected) + r
                value = p.pop(x)
                p = [v - (v > value) for v in p]
                selected = {i - (i > x) for i in selected}
            child = sum(map(len, adjacent_certificate(p, b - 3)))
            assert original - child == charge <= 3 * (n - 3)
            tested += 1
    print("Actual optimal adjacent routes at prescribed cuts:", tested, "reductions")


def rotate(state, start, width, sign):
    slots = [(start + i) % len(state) for i in range(width)]
    window = [state[i] for i in slots]
    for j, i in enumerate(slots):
        state[i] = window[(j + sign) % width]


def embedded_board(live, cut, origin):
    """Label -1 is the erased wire. Live coordinates remember its integer winding."""
    m, n = len(live), len(live) + 1
    result = [None] * n
    result[(origin + cut) % n] = -1
    for j, label in enumerate(live):
        result[(origin + live_site(j, cut, m)) % n] = label
    return result


def project_turn(n, cut, origin, start, sign):
    """Return the new marker cut and the signed child action (width zero, three or four)."""
    m = n - 1
    h = (origin + cut - start) % n
    if h >= 4:
        distance = (start - origin - cut) % n
        return cut, (cut + distance - 1) % m, 4
    if (sign == 1 and h == 0) or (sign == -1 and h == 3):
        return cut + 3 * sign, 0, 0
    return cut - sign, (cut - h) % m, 3


def check_physical_projection():
    rng = Random(1052)
    total = {0: 0, 3: 0, 4: 0}
    for n in range(7, 26):
        m = n - 1
        live = list(range(m))
        rng.shuffle(live)
        for cut in (-2*n-1, -n, -1, 0, 1, n+2, 3*n):
            origin = rng.randrange(n)
            parent = embedded_board(live, cut, origin)
            for start in range(n):
                for sign in (-1, 1):
                    full = parent.copy()
                    rotate(full, start, 4, sign)
                    after, j, size = project_turn(n, cut, origin, start, sign)
                    child = live.copy()
                    if size:
                        rotate(child, j, size, sign)
                    assert embedded_board(child, after, origin) == full
                    total[size] += 1
    print("Physical projection on labeled sites by child cycle width:", total)


def perturbed_rotation(n):
    return tuple((3 + x) % n for x in (1, 0, *range(2, n)))


def check_paired_half_turn():
    for t in range(5, 55):
        n = 2 * t
        p = tuple(((i ^ 1) + t) % n for i in range(n))
        w = minimum_lift(p)
        assert displacements(w) == [1 - t, t - 1] * t
        child, history = reduce_pairs(w)
        assert displacements(child) == [4 - t, t - 4] * (t - 3)
        assert [abs(e.travel) for e in history] == [t-1, t-1, t-2, t-2, t-3, t-3]
        assert sum(outgoing_counts(w)) - sum(outgoing_counts(child)) == 3 * (n - 4)
    print("Paired half-turns keeping their physical phase after three erasures:", 50)


def check_obstructions():
    # A swap of the first two entries of the three-step rotation.
    words = turns = 0
    for n in range(12, 97):
        p = perturbed_rotation(n)
        w = minimum_lift(p)
        assert sum(outgoing_counts(w)) == 3 * (n - 3) - 1
        for direction in (-1, 1):
            child, _ = reduce_pairs(w, first=direction)
            assert child == tuple(range(n - 6))
        # All three negative wires disappear in any balanced six-label removal.
        # The surviving positive wires have displacements 2 or 3 and never cross.
        d = displacements(w)
        assert sorted(x for x in d if x < 0) == [3-n, 3-n, 4-n]
        assert set(x for x in d if x >= 0) == {2, 3}
        word = (*range(n - 3, 3, -1), -1, -3, -3, 2)
        full = list(p)
        for move in word:
            rotate(full, abs(move) - 1, 4, 1 if move > 0 else -1)
        assert len(word) == n - 2 and full == list(range(n))
        if n >= 18:
            # Remove the six largest target labels instead. The initial six
            # sweeps across those labels induce no live crossings.
            assert p[:n-9] + p[n-3:] == perturbed_rotation(n - 6)
        words += 1
        turns += len(word)
    print("Exact perturbed three-step rotations:", words, "physical words,", turns, "moves")

    # On 6t+3 sites no single erased label of this central rotation can travel
    # entirely as the pivot of a four-turn, even after changing its winding.
    for n in range(21, 152, 6):
        b = n // 2
        assert b % 3 == 1 and n % 3 == 0
        assert all((b + k*n) % 3 for k in (-2, -1, 0, 1, 2))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_adjacent()
    check_tight_chains()
    check_prescribed_cuts()
    check_physical_projection()
    check_paired_half_turn()
    check_obstructions()
