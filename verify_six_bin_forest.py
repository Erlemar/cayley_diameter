"""Check residual prices, matching forests and their physical four-turn words."""
import argparse
from functools import cache
from itertools import permutations, product
from random import Random

from verify_six_bin_routing import (
    INV, ORDERS, chart_events, contacts, distances, inversions, local_word, residuals,
)
from verify_triple_tiles import turn
from verify_weighted_bins import TwelveSiteWords, arc_data
from wrapped4_blocks import exchange
from wrapped4_general import shifted
from wrapped4_six_blocks import Bank


@cache
def options(rank):
    # One cheapest preparation for each inversion count pair in {0,1,2}^2.
    result = {}
    for root, high, low, a, b in residuals(3):
        if max(a, b) <= 2:
            key = (a, b)
            price = 3*distances(root)[rank]+a+b-9
            if key not in result or price < result[key][0]:
                result[key] = price, root, high, low
    return result


def price(rank, rh, rl):
    return min(row[0]+2*((rh+a)%3)+2*((rl+b)%3)
               for (a, b), row in options(rank).items())


def check_runs():
    worst = [min(row[0] for row in options(i).values()) for i in range(720)]
    assert max(worst) == 3 and [i for i in range(720) if worst[i] == 3] == [127]
    assert options(127)[0, 0][0] == 3
    for e1, e2 in product(range(2), repeat=2):
        assert max(-3-e1-e2+price(i, -e1, -e2) for i in range(720)) <= 3
    fail = [i for i in range(720)
            if -5+3*(1-INV[i]%2)+price(i, 2, 2) > 3]
    assert fail == [0] and options(0)[0, 0][0] == 0
    pair_count = 0
    # Both extracted bins are in the same fixed run and use the same orientation.
    future = {(a, b): [price(i, a-1, b-1) for i in range(720)]
              for a, b in product(range(3), repeat=2)}
    for u in range(720):
        for v in range(720):
            if (INV[u]+INV[v])%2:
                assert min(row[0]+future[key][v]-5 for key, row in options(u).items()) <= 0
                pair_count += 1
    print("Verified the centered singleton prices and", pair_count, "odd ordered end pairs")


def interlace(x, y):
    a, b = x
    c, d = y
    return a < c < b < d or c < a < d < b


def retained_pairs(pi):
    kept = []
    for i, j in enumerate(pi):
        if i < j and pi[j] == i and all(not interlace((i, j), c) for c in kept):
            kept.append((i, j))
    return kept


def check_arbitrary():
    count = 0
    for r in range(2, 9):
        for pi in permutations(range(r)):
            pos, _, levels, crossings = arc_data(pi, [6]*r)
            f = sum(i == j for i, j in enumerate(pi))
            m, p, h, z = r-f, len(pos), len(levels), len(crossings)
            core = 2*len(retained_pairs(pi))
            assert m-core <= 3*h+6*z
            if h or z:
                penalty = 18*h+36*z
                if core >= 4:
                    cap = 6*m-3*min(m, 5*core//2)-3*core+8-penalty
                    assert cap <= 0
                    if 2*p == m:
                        assert cap+9 <= 3
                else:
                    cap = 6*m-penalty
                    if m >= 4 and min(p, m-p) >= 2:
                        cap = min(cap, 6*m-12-penalty)
                    assert cap <= 0
                    if 2*p == m:
                        if m >= 6:
                            cap = min(cap, 6*m-18-penalty)
                        assert cap+9 <= 3
            count += 1
    print("Checked deletion and both offset bounds on", count, "arbitrary coarse orders")


def forest(chords, edges):
    # The two paths follow a matching between every two successive chord pairs.
    first, second = chords[0]
    paths = [[first], [second]]
    for a, b in chords[1:]:
        if frozenset((paths[0][-1], a)) not in edges:
            a, b = b, a
        for path, v in zip(paths, (a, b)):
            assert frozenset((path[-1], v)) in edges
            path.append(v)
    tree = {v: set() for path in paths for v in path}
    for path in paths:
        for v, w in zip(path, path[1:]):
            tree[v].add(w)
            tree[w].add(v)
    for a in paths[0]:
        for b in paths[1]:
            if frozenset((a, b)) in edges:
                tree[a].add(b)
                tree[b].add(a)
                return tree, [set(paths[0]+paths[1])]
    return tree, list(map(set, paths))


def matchings(sites):
    if not sites:
        yield ()
    else:
        for j in range(1, len(sites)):
            for other in matchings(sites[1:j]+sites[j+1:]):
                yield ((sites[0], sites[j]),)+other


def check_diagrams():
    count = 0
    for k in range(2, 7):
        for chords in matchings(tuple(range(2*k))):
            # Put one fixed bin in each gap. Its contacts also test every possible gap.
            pairs = [(2*a, 2*b) for a, b in chords]
            pi = list(range(4*k))
            for a, b in pairs:
                pi[a], pi[b] = b, a
            _, _, events = chart_events(pi, {i: 3 for i in range(1, 4*k, 2)})
            sides, edges = contacts(pi, events)
            for j, first in enumerate(pairs):
                for second in pairs[j+1:]:
                    if not interlace(first, second):
                        assert all(sum(frozenset((v, w)) in edges for w in second) == 1
                                   for v in first)
                        assert all(sum(frozenset((v, w)) in edges for v in first) == 1
                                   for w in second)
            if not any(interlace(a, b) for j, a in enumerate(pairs) for b in pairs[j+1:]):
                tree, parts = forest(pairs, edges)
                assert max(map(len, tree.values())) <= 3
                if len(parts) == 2:
                    assert any(all(neighbors & c for c in parts) for neighbors in sides.values())
            count += 1
    print("Checked both strands and the mixed gaps on", count, "labeled chord diagrams")


def sponsors(requests, sides, active, capacity):
    owner = {}

    def augment(token, seen):
        for i in sorted(sides[token] & active):
            for copy in range(capacity):
                slot = i, copy
                if slot in seen:
                    continue
                seen.add(slot)
                if slot not in owner or augment(owner[slot], seen):
                    owner[slot] = token
                    return True
        return False

    for v in requests:
        assert augment(v, set())
    return {token: slot[0] for slot, token in owner.items()}


def sorting_path(rank):
    p = list(ORDERS[rank])
    states = [tuple(p)]
    def swap(j):
        p[j], p[j+1] = p[j+1], p[j]
        states.append(tuple(p))
    for _ in range((14+INV[rank]%2-INV[rank])//2):
        swap(0)
        swap(0)
    for j in range(6):
        while p.index(j) != j:
            swap(p.index(j)-1)
    return states


def allocate_tree(tree, parts, left, allocations):
    for component in parts:
        root = next(v for v in component if len(tree[v]) == 1)
        parent = {root: None}
        order = [root]
        for v in order:
            for w in tree[v]-parent.keys():
                parent[w] = v
                order.append(w)
        for v in reversed(order[1:]):
            w = parent[v]
            pay = left[w] if w == root else (-left[v])%3
            assert left[w] >= pay
            edge = frozenset(((v, 'M'), (w, 'M')))
            allocations[edge] = {v: left[v], w: pay}
            left[w] -= pay
            left[v] = 0
    assert not any(left.values())


def replay(pi, blocks, tables, bank):
    # Each fixed interval is a maximal run. Each moving interval has one six-site bin.
    weights = [6*len(a) for a in blocks]
    r = sum(weights)//6
    n = 6*r
    offsets = {i: w//2 for i, w in enumerate(weights) if pi[i] == i}
    b, sizes, events = chart_events(pi, offsets, weights)
    sides, edges = contacts(pi, events)
    _, _, levels, crossings = arc_data(pi, weights)
    h, z = len(levels), len(crossings)
    core = retained_pairs(pi)
    assert len(core) >= 2
    tree, parts = forest(core, edges)
    active = set(tree)
    at = 0
    front, back, charges, residual, paths = [], [], [], {}, {}
    for i, shape in enumerate(blocks):
        if i in offsets:
            if len(shape) == 1:
                rank = shape[0]
                key, row = min(options(rank).items(), key=lambda item: (item[1][0], sum(item[0])))
                charge, root, high, low = row
                a, c = local_word(rank, root)
                residual[i, 'H'], residual[i, 'L'] = high, low
            else:
                _, _, a, c = bank.centered(shape)
                charge = 3*(sum(INV[j] for j in shape)%2)
                for half in 'HL':
                    residual[i, half] = (0, 1, 2)  # first triple of the band
            charges.append(charge)
            front.extend(shifted(a, at, n))
            back.extend(shifted(c, b+at, n))
        elif i in active:
            paths[i] = sorting_path(shape[0])
        else:
            front.extend(shifted(tables.word(ORDERS[shape[0]], 0, 12), at, n))
        at += weights[i]
    counts = {v: inversions(s) for v, s in residual.items() if inversions(s)}
    assigned = sponsors(counts, sides, active, 5 if h or z else 2)
    repair = None
    def margin():
        extra = sum(2*((sum(len(paths[i])-1 for i in c)
                        +sum(counts[v] for v in assigned if assigned[v] in c))%3)
                    for c in parts)
        return (sum(charges)-3*len(active)-sum(INV[blocks[i][0]]%2 == 0 for i in active)
                -18*h-36*z+extra)
    if margin() > 3:
        assert not h and not z and len(parts) == 2
        half = next(v for v, adj in sides.items() if all(adj & c for c in parts))
        if half in assigned:
            other = next(c for c in parts if assigned[half] not in c)
            assigned[half] = min(sides[half] & other)
            assert margin() <= 3
        else:
            repair = half, [min(sides[half] & c) for c in parts]
    left = {i: len(s)-1 for i, s in paths.items()}
    allocations, half_actions = {}, {}
    def contact(v, i, amount, temporary=False):
        edge = frozenset((v, (i, 'M')))
        left[i] -= 3-amount
        allocations[edge] = {i: 3-amount}
        half_actions[edge] = v, temporary
    for v, i in assigned.items():
        contact(v, i, counts[v])
    if repair:
        v, pair = repair
        for i in pair:
            contact(v, i, 1, True)
    allocate_tree(tree, parts, left, allocations)
    index = dict.fromkeys(active, 0)
    middle = []
    for start, u, v in events:
        edge = frozenset((u, v))
        if edge not in allocations:
            middle.extend(exchange(start, sizes[u], sizes[v], n))
            continue
        diff = {}
        for i, amount in allocations.pop(edge).items():
            old = paths[i][index[i]]
            index[i] += amount
            new = paths[i][index[i]]
            diff[i, 'M'] = tuple(new.index(x) for x in old)
        if edge in half_actions:
            half, temporary = half_actions[edge]
            old = residual[half]
            new = (old[1], old[0], old[2]) if temporary else tuple(range(3))
            diff[half] = tuple(new.index(x) for x in old)
            residual[half] = new
        # A long fixed band can use its first triple for the temporary interchange.
        if sizes[u] > len(diff[u]):
            tail = sizes[u]-len(diff[u])
            middle.extend(exchange(start+len(diff[u]), tail, sizes[v], n))
        a, c = diff[u], diff[v]
        local = tuple(len(c)+x for x in a)+c
        middle.extend(shifted(tables.word(local, 0, 12), start, n))
        if sizes[v] > len(c):
            middle.extend(exchange(start+len(c), sizes[u], sizes[v]-len(c), n))
    assert not allocations and all(index[i]+1 == len(paths[i]) for i in active)
    assert all(tuple(sorted(s)) == s for s in residual.values())
    starts = [sum(weights[:i]) for i in range(len(weights))]
    state = [(b+starts[j]+6*k+x)%n for i, j in enumerate(pi)
             for k, rank in enumerate(blocks[i]) for x in ORDERS[rank]]
    word = front+middle+back
    for move in word:
        turn(state, move, True)
    assert state == list(range(n)) and len(word) <= 3*r*r+1
    if h or z:
        assert 3*len(word) <= b*(n-b)
    return len(word), repair is not None


def check_words(tables):
    rng = Random(332117)
    bank = Bank()
    words = turns = bridges = 0
    for k in range(2, 7):
        for j in range(9):
            if j%3 == 0:
                pairs = [(i, 2*k-1-i) for i in range(k)]
            elif j%3 == 1:
                pairs = [(2*i, 2*i+1) for i in range(k)]
            else:
                pairs = [(0, 2), (1, 3)]+[(2*i, 2*i+1) for i in range(2, k)]
                if k == 2:
                    continue
            pi = list(range(4*k))
            for a, c in pairs:
                pi[2*a], pi[2*c] = 2*c, 2*a
            shapes = [(rng.randrange(720),) for _ in pi]
            if j in (0, 3):
                sides, edges = contacts(pi, chart_events(pi, {i: 3 for i in range(1, 4*k, 2)})[2])
                _, parts = forest([(2*a, 2*c) for a, c in pairs], edges)
                assert len(parts) == 2
                shapes = [(719,) if i%2 == 0 else (127,) for i in range(4*k)]
                for c in parts:
                    shapes[min(c)] = (718,)
                if j == 3:
                    shapes = [(0, 127) if i%2 else a for i, a in enumerate(shapes)]
            elif j%2:
                for i in range(1, 4*k, 2):
                    shapes[i] = tuple(rng.randrange(720) for _ in range(1+rng.randrange(3)))
            length, bridge = replay(pi, shapes, tables, bank)
            words += 1
            turns += length
            bridges += bridge
    print("Replayed", words, "forest words with", turns, "turns and", bridges, "temporary interchanges")
    turns = 0
    for j in range(36):
        # Preserve two nested reciprocal chords and insert a separate longer cycle.
        m = 7+j%4
        pi = list(range(2*m))
        for i, target in ((0, 6), (6, 0), (2, 4), (4, 2)):
            pi[i] = target
        cycle = list(range(8, 2*m, 2))
        rng.shuffle(cycle)
        for u, v in zip(cycle, cycle[1:]+cycle[:1]):
            pi[u] = v
        shapes = [tuple(rng.randrange(720) for _ in range(1+rng.randrange(2)))
                  if i%2 else (rng.randrange(720),) for i in range(2*m)]
        length, _ = replay(pi, shapes, tables, bank)
        turns += length
    print("Replayed 36 further words containing longer coarse cycles with", turns, "turns")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables', help='directory with the twelve-site offset-zero table')
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_runs()
    check_diagrams()
    check_arbitrary()
    if args.tables:
        check_words(TwelveSiteWords(args.tables))
