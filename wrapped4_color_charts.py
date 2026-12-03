"""Sort a physical permutation using triple deletion in both canonical gatherings.

Fixed singleton components are assigned to the two bands in cyclic order.
All large counts and normal forms below are computed from the labeled input.
"""

from dataclasses import dataclass
from itertools import permutations
from random import Random

from verify_complementary_paths import decode, paths
from wrapped4_color_reduction import normal_form, stable_charge, stable_route
from wrapped4_general import minimum_lift, shifted, undo
from wrapped4_subsequence_sort import increasing_subsequence, insertion_word, insertions
from wrapped4_uniform_bridges import physical_action


def components(y):
    ends = []
    first = 0
    maximum = -1
    for i, image in enumerate(y):
        maximum = max(maximum, image)
        if maximum == i:
            ends.append((first, i+1))
            first = i+1
    return ends


def reindex(y, seam):
    n = len(y)
    return [(y[(seam+i) % n]-seam) % n for i in range(n)]


def inv(order):
    return sum(x > y for i,x in enumerate(order) for y in order[i+1:])


@dataclass(frozen=True)
class Chart:
    offset: int
    seam: int
    masks: tuple
    orders: tuple
    length: int
    defect: int
    active: int
    pieces: int
    gap_one: int
    gap_two: int
    disorder: int

    def word(self):
        n = len(self.masks[0])
        branches = []
        for mask, order in zip(self.masks, self.orders):
            moves = stable_route(mask)
            for source, target in insertions(order):
                moves.extend(insertion_word(source, target))
            branches.append(moves)
        front, rear = branches
        return (list(shifted(front, self.seam, n))
                + list(shifted(undo(rear), self.seam+self.offset, n)))

    def excess_bound(self):
        return sum(stable_charge(mask) for mask in self.masks)+14*self.disorder


def chart(x, offset=None):
    """Choose an ordinary canonical width, or use the supplied feasible width."""
    n = len(x)
    if not n or sorted(x) != list(range(n)):
        raise ValueError("Expected a nonempty permutation on 0,...,n-1")
    if offset is None:
        offset = max(v-i for i,v in enumerate(minimum_lift(x)))
    if not 0 <= offset < n:
        raise ValueError("The offset must be a site of the circle")
    y = [(v-offset) % n for v in x]
    pieces = [(a,b) for a,b in components(y) if b>a+1]
    base = pieces[0][0] if pieces else 0
    y = reindex(y, base)
    pieces = [(a,b) for a,b in components(y) if b>a+1]
    active = {i for a,b in pieces for i in range(a,b)}
    gaps = [(pieces[(j+1) % len(pieces)][0]-end) % n
            for j,(_,end) in enumerate(pieces)]
    outside = [i for i in range(n) if i not in active]
    inside = [i for i in sorted(active) if y[i] == i]
    selected = {i for i in range(n) if y[i] > i}
    quota = offset-len(selected)
    if not 0 <= quota <= len(outside)+len(inside):
        raise ValueError("The supplied width is outside the ordinary quota")
    exterior = min(quota,len(outside))
    selected.update(outside[:exterior])
    selected.update(inside[:quota-exterior])
    seam = (outside[exterior-1]+1) % n if exterior else 0
    y = reindex(y,seam)
    selected = {(i-seam) % n for i in selected}
    requests = (sorted(selected, key=y.__getitem__),
                [v for i,v in enumerate(y) if i not in selected])
    masks, orders = [], []
    for requested in requests:
        ranks = {site:rank for rank,site in enumerate(requested)}
        masks.append("".join("0" if i in ranks else "1" for i in range(n)))
        orders.append([ranks[j] for j in sorted(ranks)])
    area = sum(v-i for i,v in enumerate(y) if v>i)
    defect = 2*area-inv(y)
    disorder = sum(len(order)-len(increasing_subsequence(order)) for order in orders)
    return Chart(offset, (base+seam) % n, tuple(masks), tuple(orders),
                 offset*(n-offset)-defect, defect, len(active), len(pieces),
                 sum(g%3==1 for g in gaps), sum(g%3==2 for g in gaps), disorder)


def verify():
    def inspect(c):
        if c.pieces:
            bound = c.active+c.gap_one-c.gap_two+3
            assert all(len(normal_form(mask)) <= bound for mask in c.masks), c
        from wrapped4_binary_excess import inversions
        assert sum(inversions(s) for s in c.masks)+sum(map(inv,c.orders)) == c.length

    small = 0
    for n in range(2,9):
        for x in permutations(range(n)):
            c = chart(x)
            inspect(c)
            small += 1
    ordered = 0
    for n in range(2,10):
        for path in paths(n):
            y, rows = decode(path)
            x = [(v+len(rows)) % n for v in y]
            c = chart(x,len(rows) % n)
            inspect(c)
            assert c.disorder == 0
            ordered += 1
    rng = Random(721134)
    words = moves = 0
    for n in range(12,91):
        for trial in range(15):
            y = list(range(n))
            if trial < 4:
                rng.shuffle(y)
                x = y
                c = chart(x)
            else:
                start = rng.randrange(5)
                while start < n:
                    end = min(n,start+rng.randrange(2,10))
                    block = y[start:end]
                    rng.shuffle(block)
                    y[start:end] = block
                    start = end+rng.randrange(9)
                positive = sum(j>i for i,j in enumerate(y))
                fixed = sum(i==j for i,j in enumerate(y))
                b = rng.randrange(positive,min(n-1,positive+fixed)+1)
                x = [(v+b) % n for v in y]
                c = chart(x,b)
            inspect(c)
            word = c.word()
            assert physical_action(x,word) == list(range(n))
            assert 3*len(word) <= c.length+c.excess_bound()
            if c.pieces:
                limit = 2*(c.active+c.gap_one-c.gap_two)+86+42*c.disorder
                assert 3*(3*len(word)-c.length) <= limit
            words += 1
            moves += len(word)
    print(f"{small:,} unrestricted small charts and {ordered:,} two-color charts checked.")
    print(f"{words:,} full wrapped words replayed, totaling {moves:,} turns.")


if __name__ == "__main__":
    verify()
