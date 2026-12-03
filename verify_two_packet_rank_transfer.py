"""Single-packet cut ranks and trace-preserving six-site transfers for paired half-turns."""

from itertools import chain, combinations
from random import Random

from agy_branch.verify_six_site_scattered_transport import (
    apply_word, b_cap, chi_chamber, compile_two_phase_step, edges_of_move, f_embed,
    invert_word, packet_starts_2, paired_half_turn, shift_word, single_packet_dp,
)
from verify_paired_off_home_triples import sorting_word as off_home_word
from verify_six_site_trace_lift import Geometry, project_word
from wrapped4_alternating import (
    EIGHT_RAISED, FIVE_RAISED, TEN_RAISED, TILES, adjacent_steps,
    alternating_word, certify_tile, perfect_finish, select_tiles, uniform_symbols,
)
from wrapped4_general import minimum_lift, outgoing_counts, target


def comparison_network(m, word):
    """Return the literal source coordinates and their descending comparator network."""
    literal = list(range(m))
    network = literal.copy()
    repeated = []
    same_type_swaps = 0
    for move in word:
        for edge in adjacent_steps(move):
            left, right = edge % m, (edge + 1) % m
            wrap = m if right == 0 else 0
            x, y = literal[left], literal[right] + wrap
            same_type_swaps += (x-y) % 2 == 0
            if x > y:
                repeated.append((y, x))
            literal[left], literal[right] = y, x-wrap
            x, y = network[left], network[right] + wrap
            if x < y:
                network[left], network[right] = y, x-wrap
    return literal, network, repeated, same_type_swaps


def packet_cost(network, a, e):
    """The count of high origins strictly left of e, summed over integer copies."""
    m = len(network)
    rank = sum(max(0, (e-1-i)//m - (a-1-source)//m)
               for i, source in enumerate(network))
    return a-e + 2*rank


def symbolic_last_wire(tile, residue):
    """Every comparison is certified over the half-line by its slope and base value."""
    certify_tile(tile, residue)
    code = uniform_symbols(residue, tile.pairs)
    base = tile.minimum_base
    wires = list(range(1, len(code) + 1))
    bad = []
    for move in tile.moves:
        for i in adjacent_steps(move):
            (a, b), (u, v) = code[i:i+2]
            descent = a*base+b > u*base+v
            assert a == u or descent == (a > u)
            if descent:
                code[i:i+2] = [(u, v), (a, b-1)]
            else:
                bad.append(tuple(sorted(wires[i:i+2])))
                code[i:i+2] = [(u, v+1), (a, b)]
            wires[i], wires[i+1] = wires[i+1], wires[i]
    assert all(len(wires) not in pair for pair in bad)
    return len(bad), max((max(pair) for pair in bad), default=0)


def paired_child(p):
    if p < 6:
        raise ValueError("The paired transfer requires at least six child pairs.")
    if p % 3 == 1:
        _, _, prefix, suffix = off_home_word(p)
        h = (p+1) % 2
        s = h+2-p
        blocked = {(s+j) % (2*p) for j in (1, 2, 3, 5, 6)}
        cut = next(a for a in range(0, 2*p, 2) if a not in blocked)
        return prefix + suffix, cut
    return alternating_word(p, p-1), 0


def outward_step(m, cuts, move):
    start = abs(move)-1
    left, right = cuts
    j = (left-start) % m
    if 0 < j < 4:
        left -= 1 if move > 0 else j
    j = (right-start) % m
    if 0 < j < 4:
        right += 4-j if move > 0 else 1
    return left, right


def folded_transport(m, child, start, start_tie, end, end_tie):
    """Lift two independent optimal paths, folding away every redundant packet exchange."""
    solutions = [single_packet_dp(m, child, a, e) for a, e in zip(start, end)]
    paths = [path for _, path in solutions]
    strip = chi_chamber(m, start, start_tie)
    last_strip = chi_chamber(m, end, end_tie)
    initial_strip = strip
    direction = 1 if last_strip > strip else -1
    original = start
    physical = []

    def fold(cuts):
        x, y = cuts
        residue = (x-y-strip*m) % (2*m)
        diff = strip*m + min(residue, 2*m-residue)
        pair = ((x+y+diff)//2, (x+y-diff)//2)
        tie = int(diff % m == 0 and diff//m == strip)
        assert chi_chamber(m, pair, tie) == strip
        return pair, tie

    def enter_next_strip():
        nonlocal strip
        if strip == last_strip:
            return
        wall = m*(strip+1 if direction > 0 else strip)
        if original[0]-original[1] == wall:
            pair, before = fold(original)
            strip += direction
            assert fold(original) == (pair, 1-before)
            physical.extend(compile_two_phase_step(m, pair, before, pair, 1-before, 0))

    def emit(next_cuts, move):
        nonlocal original
        old, old_tie = fold(original)
        new, new_tie = fold(next_cuts)
        physical.extend(compile_two_phase_step(m, old, old_tie, new, new_tie, move))
        original = next_cuts
        enter_next_strip()

    def free_to(cuts):
        for r in range(2):
            while original[r] != cuts[r]:
                nxt = list(original)
                nxt[r] += 1 if cuts[r] > nxt[r] else -1
                emit(tuple(nxt), 0)

    enter_next_strip()
    for t, move in enumerate(child):
        after = tuple(path[t+1] for path in paths)
        mid = list(original)
        for r, c in enumerate(original):
            j = (c-abs(move)+1) % m
            if 0 < j < 4:
                exit_cut = c+4-j if move > 0 else c-j
                if after[r] == exit_cut:
                    mid[r] = exit_cut
        free_to(mid)
        emit(after, move)
    free_to(end)
    assert strip == last_strip and fold(original)[0] == end
    expected = len(child)+sum(cost for cost, _ in solutions)+3*abs(strip-initial_strip)
    assert len(physical) == expected
    return physical


def check_folding():
    rng = Random(1065)
    crossings = set()
    for _ in range(70):
        m = rng.randrange(4, 12)
        n = m+6
        start = tuple(rng.randrange(-m, m+1) for _ in range(2))
        end = tuple(rng.randrange(-2*m, 2*m+1) for _ in range(2))
        ts, te = rng.randrange(2), rng.randrange(2)
        child = [rng.choice((-1, 1))*rng.randint(1, m) for _ in range(rng.randrange(15))]
        word = folded_transport(m, child, start, ts, end, te)
        _, network, _, _ = comparison_network(m, child)
        changes = abs(chi_chamber(m, start, ts)-chi_chamber(m, end, te))
        crossings.add(changes)
        assert len(word) == len(child)+3*changes+sum(packet_cost(network, a, e)
                                                      for a, e in zip(start, end))
        def geom(cuts, tie):
            marks = tuple((z+j) % n for z in packet_starts_2(m, cuts, tie) for j in range(3))
            return Geometry(marks, f_embed(m, cuts, 0) % n)
        final, trace = project_word(n, geom(start, ts), word)
        assert final == geom(end, te)
        assert trace == tuple(chain.from_iterable(edges_of_move(m, abs(v)-1, v) for v in child))
    return sorted(crossings)


def monotone_middle(m, child, start, end, exchange):
    """Separate two triples from one gap until their cuts are one period apart."""
    _, ranks, _, _ = comparison_network(m, child)
    assert end[0] <= start <= end[1] and end[1]-end[0] == m
    assert all(packet_cost(ranks, start, e) == abs(e-start) for e in end)
    cuts = (start, start)
    middle = []
    for move in child:
        new = outward_step(m, cuts, move)
        assert end[0] <= new[0] <= cuts[0] <= start <= cuts[1] <= new[1] <= end[1]
        middle.extend(compile_two_phase_step(m, cuts, int(cuts == end),
                                              new, int(new == end), move))
        cuts = new
    middle.extend(compile_two_phase_step(m, cuts, int(cuts == end), end, 1, 0))
    if exchange:
        middle.extend(compile_two_phase_step(m, end, 1, end, 0, 0))
    assert len(middle) == len(child)+m+3*int(exchange)
    return middle


def paired_parent(p):
    """Return the parent word and its exact child trace in the rotated chart."""
    base, cut = paired_child(p)
    m, t, n = 2*p, p+3, 2*p+6
    child = shift_word(base, t-cut, m)
    end = (3, m+3)
    middle = monotone_middle(m, child, t, end, exchange=False)
    local = [t+2, t+2] + middle + [2, 2]
    phase = t % 2
    parent = shift_word(local, phase, n)
    board = paired_half_turn(n)
    assert apply_word(board, parent) == list(range(n))
    geom = Geometry(tuple((phase+i) % n for i in range(t, t+6)), phase)
    final, trace = project_word(n, geom, parent)
    expected = tuple(chain.from_iterable(edges_of_move(m, abs(v)-1, v) for v in child))
    assert trace == expected and final.zero == (f_embed(m, end, 0)+phase) % n
    return parent, child


def straight_six_parent(v, child, left):
    """Insert six consecutive common-diagonal marks around a cut of the child lift."""
    m, n = len(v), len(v)+6
    right = m-left
    end = (-left, right)
    assert all(-left <= dest-i <= right for i, dest in enumerate(v))
    w = [i-left-3 for i in range(3)] + [i+right+3 for i in range(3, 6)]
    w.extend(f_embed(m, end, dest) for dest in v)
    assert sorted(x % n for x in w) == list(range(n)) and sum(w) == n*(n-1)//2
    board = [x % n for x in w]
    length = sum(outgoing_counts(v))+3*(n-3)
    assert sum(outgoing_counts(w)) == sum(outgoing_counts(minimum_lift(board))) == length
    parent = monotone_middle(m, child, 0, end, exchange=True)
    assert apply_word(board, parent) == list(range(n))
    final, trace = project_word(n, Geometry(tuple(range(6)), 6), parent)
    assert final.zero == f_embed(m, end, 0) % n
    assert trace == tuple(chain.from_iterable(edges_of_move(m, abs(move)-1, move) for move in child))
    return w, parent


def check_straight_six():
    rng = Random(1064)
    count = 0
    for m in (4, 9, 14, 21, 27, 32, 48, 61):
        for _ in range(4):
            # Shuffling ordered triples in two independent intervals keeps the lift in range.
            blocks = m//3
            first, second = list(range(blocks//2)), list(range(blocks//2, blocks))
            rng.shuffle(first)
            rng.shuffle(second)
            v = [3*g+j for g in first+second for j in range(3)] + list(range(3*blocks, m))
            disp = [dest-i for i, dest in enumerate(v)]
            for left in sorted({-min(disp), m-max(disp)}):
                child = perfect_finish(outgoing_counts(v))
                _, parent = straight_six_parent(v, child, left)
                assert 3*len(parent) == sum(outgoing_counts(v))+3*(m+3)
                count += 1
    v = [*range(3, 6), *range(3), *range(6, 15)]
    child = perfect_finish(outgoing_counts(v))
    initial_size, initial_length = len(v), len(child)
    for k, cut in enumerate((3, 10, 1, 17, 12), 1):
        m = len(v)
        v = [target(v, i+cut)-cut for i in range(m)]
        child = shift_word(child, -cut, m)
        left = max(i-dest for i, dest in enumerate(v))
        v, child = straight_six_parent(v, child, left)
        assert len(child) == initial_length+k*initial_size+3*k*k
    return count


def check_rank():
    rng = Random(1058)
    count = 0
    for m in (4, 5, 7, 11):
        for _ in range(15):
            word = [rng.choice((-1, 1))*rng.randint(1, m) for _ in range(rng.randrange(16))]
            literal, network, repeated, _ = comparison_network(m, word)
            for _ in range(12):
                a, e = rng.randrange(-2*m, 2*m), rng.randrange(-3*m, 3*m)
                exact = single_packet_dp(m, word, a, e)[0]
                backward = sum((a-1-low)//m - (a-1-high)//m for low, high in repeated)
                assert packet_cost(network, a, e) == exact
                assert 0 <= exact-packet_cost(literal, a, e) <= 2*backward
                assert packet_cost(network, a, e) == packet_cost(network, a+m, e+m)
                count += 1
    return count


def check_clean_phases(p, word):
    m = 2*p
    literal, network, repeated, same_steps = comparison_network(m, word)
    for source in range(m):
        target = source + (p-1 if source % 2 else 1-p)
        assert literal[target % m] + (target//m)*m == source
    blocked_same, blocked_opposite = set(), set()
    opposite_recrosses = False
    for low, high in repeated:
        blocked = blocked_same if (low-high) % 2 == 0 else blocked_opposite
        if (low-high) % 2:
            opposite_recrosses = True
        blocked.update(a % m for a in range(low+1, high+1) if a % 2 == 0)
    assert 2*len(blocked_same) <= same_steps
    if not opposite_recrosses:
        assert same_steps == 3*len(word)-p*(p-1)
    forbidden = set()
    for i, source in enumerate(network):
        displacement = i-source
        if displacement < -p:
            forbidden.update(a % m for a in range(i+p+1, source+1))
        if displacement > p:
            forbidden.update(a % m for a in range(source+1, i-p+1))
    for a in range(0, m, 2):
        zero = packet_cost(network, a, a-p) + packet_cost(network, a, a+p) == 2*p
        assert zero == (a not in forbidden)
        assert zero or a in blocked_same or a in blocked_opposite
    return len(blocked_opposite)


def check_split():
    # A sharp universal theorem, with a small independent check of the iff.
    count = 0
    for m in range(4, 15):
        for bars in combinations(range(m+5), 5):
            bounds = (-1, *bars, m+5)
            gaps = [y-x-1 for x, y in zip(bounds, bounds[1:])]
            sides = [gaps[i]+gaps[(i+1)%6] for i in range(6)]
            for a in range(m//2+1):
                feasible = any(sides[i] <= a and sides[(i+3)%6] <= m-a for i in range(6))
                assert feasible == (min(sides) <= a)
                count += 1
    return count


def diagonal_counterexample(k):
    a, b = 3*k, 3*k+6
    n, m = a+b, 6*k
    left, right = [0, a+1, a+2], [a+3, a+4, a+5]
    marks = set(left+right)
    live = [i for i in range(n) if i not in marks]
    w = [None]*n
    for i in left:
        w[i] = i-a
    for i in right:
        w[i] = i+b
    for j, i in enumerate(live):
        q, r = divmod(j-(b-3), m)
        w[i] = live[r]+q*n+b
        assert abs(w[i]-i) <= 3
    assert len(set(v % n for v in w)) == n and sum(w) == n*(n-1)//2
    # Move each of the last two left marks back three live sites per turn.
    gather = []
    for initial in left[1:]:
        gather.extend(-((i-3) % n+1) for i in range(initial, initial-a, -3))
    # On the identity move the first left target forwards through its live gap.
    target_gather = [(i % n)+1 for i in range(-a, 0, 3)]
    src_starts = (0, a+3)
    dst_starts = (0, a+3+b)
    def cuts(starts):
        ch = (starts[0]-starts[1])//n
        return (starts[0]-3-3*ch, starts[1]+3*ch)
    cs, ce = cuts(src_starts), cuts(dst_starts)
    assert tuple(packet_starts_2(m, cs)) == src_starts
    assert tuple(packet_starts_2(m, ce)) == dst_starts
    middle = compile_two_phase_step(m, cs, 0, ce, 0, 0)
    board = [v % n for v in w]
    total = gather+middle+invert_word(target_gather)
    assert apply_word(board, total) == list(range(n))
    assert (len(gather), len(middle), len(target_gather)) == (2*k, 3*k+9, k)
    assert len(total) == n+3
    return len(total)


def main():
    print(f"{check_rank()} rank costs checked against independent single-packet dynamic programming")
    print("Two independent packet paths folded and physically replayed; net block exchanges:",
          check_folding())
    catalog = ((1, FIVE_RAISED), (1, TILES[1, 6]), (1, TILES[1, 8]),
               (2, TILES[2, 7]), (2, TILES[2, 9]), (2, TILES[2, 11]),
               (2, EIGHT_RAISED), (2, TEN_RAISED))
    table = [symbolic_last_wire(tile, r) for r, tile in catalog]
    assert table == [(0, 0), (3, 9), (5, 13), (5, 13), (6, 17), (7, 21), (2, 15), (3, 19)]
    print("Symbolic counts and largest sources of increasing comparisons:", table)
    for p in (6, 12):
        _, h, _, _ = comparison_network(2*p, paired_child(p)[0])
        assert [packet_cost(h, 0, e) for e in (-p, p)] == [p, p]
        print(f"Literal base p={p}, affine comparator array {h}")
    for p in range(7, 48, 3):
        word, _ = paired_child(p)
        assert check_clean_phases(p, word) == 0
        k = len(word)//2
        assert check_clean_phases(p, word[:k]+[1, -1]+word[k:]) >= 0
    print("Even-phase bounds checked on minimum-winding words and on words with inserted reversals")
    print(f"{check_split():,} oriented split thresholds checked")
    print(f"{check_straight_six()} straight-six geodesic transfers checked at both displacement endpoints"
          " and five successive insertions at different cuts")
    print("Fixed-split construction lengths for k=3,4,5,12:",
          [diagonal_counterexample(k) for k in (3, 4, 5, 12)])
    turns = cases = 0
    for p in [*range(6, 36), 36, 41, 45, 48, 51, 52, 57, 60]:
        parent, child = paired_parent(p)
        n = 2*p+6
        assert len(parent) == len(child)+n-2
        is_over = p in (8, 14) or (p >= 9 and p % 6 == 3)
        if is_over:
            assert len(parent) == b_cap(n)+1
        else:
            assert len(parent) <= b_cap(n)
        if p % 3 != 1 and p not in (6, 12):
            charge = sum(tile.charge for tile in select_tiles(p, p-1))
            assert 3*len(child) == p*(p-1)+charge
        cases += 1
        turns += len(parent)
    print(f"{cases} labeled parent words and their exact live traces replayed, {turns:,} physical turns")


if __name__ == "__main__":
    main()
