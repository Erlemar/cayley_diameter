"""Perfect four-turn words for the primitive noncrossing matchings.

halfturn_word(mate) takes the mate of every site in circular order and
returns signed, one-based circular turns sorting R_h mate. Run this file
to check the two small templates and replay complete labeled examples.
"""
from functools import cache
from itertools import product
from math import comb
from random import Random

from wrapped4_blocks import exchange
from wrapped4_general import shifted, undo
from verify_triple_tiles import turn


# Each capital/lowercase pair in the packet alphabet represents the two
# copies of one list. Core letters also distinguish the two occurrences.
BRANCH = ("zLabRlBArMcdSmDCsZ", "LzabRMcdSlZABrmDCs",
          "LlRrMmSs", ((3, 1), (6, -1), (3, 1)))
ROOT = ("LabRlBArMcdSmDCsNefTnFEt", "LabRMcdSNfeTlABrmCDsnFEt",
        "LlRrMmSsNnTt", ((2, 1), (6, 1), (5, -1), (2, 1), (5, -1)))


@cache
def routing(template):
    """Find the indicated descending exchanges on a finite symbolic list."""
    source, target, packets, core_moves = template
    assert len(set(source)) == len(source) and set(source) == set(target)
    order = list(source)
    rank = {letter: i for i, letter in enumerate(target)}
    steps = []

    def swap_blocks(i, j, k):
        left, right = order[i:j], order[j:k]
        assert left and right and min(map(rank.get, left)) > max(map(rank.get, right))
        steps.append((''.join(order[:i]), ''.join(left), ''.join(right)))
        order[i:k] = right + left

    def clear_packets():
        while True:
            for i, (a, b) in enumerate(zip(order, order[1:])):
                if (a in packets or b in packets) and rank[a] > rank[b]:
                    swap_blocks(i, i+1, i+2)
                    break
            else:
                return

    for start, direction in core_moves:
        clear_packets()
        sites = [i for i, letter in enumerate(order) if letter not in packets]
        i, k = sites[start], sites[start+3]+1
        swap_blocks(i, i+1 if direction == 1 else k-1, k)
    clear_packets()
    assert ''.join(order) == target
    return steps


def template_word(template, sizes):
    """Expand a symbolic packet into its specified multiple of three sites."""
    source, _, packets, _ = template
    assert all(sizes[c] >= 0 and sizes[c] % 3 == 0 for c in packets)

    def width(letters):
        return sum(sizes[c] if c in packets else 1 for c in letters)

    n = width(source)
    word = []
    for prefix, left, right in routing(template):
        a, b = width(left), width(right)
        if a and b:
            word.extend(exchange(width(prefix), a, b, n))
    return word


@cache
def branch_size(tree):
    if tree is None:
        return 2
    return 1 + sum(branch_size(child) for child in tree)


def subtree_word(tree, start, n, word):
    """Append a branch word. Its only unresolved pair is at the right end."""
    if tree is None:
        return
    left, right = tree
    a, b = branch_size(left), branch_size(right)
    subtree_word(left, start+1, n, word)
    subtree_word(right, start+1+2*a, n, word)
    sizes = dict.fromkeys(BRANCH[2], 0)
    sizes.update(L=a-2, l=a-2, M=b-2, m=b-2)
    word.extend(shifted(template_word(BRANCH, sizes), start, n))


def forest_word(trees):
    """Return a nonwrapping relabeling to two identical lists of chords."""
    n = 2 * sum(map(branch_size, trees))
    sizes = dict.fromkeys(ROOT[2], 0)
    result = []
    start = 0
    for tree, symbol in zip(trees, 'LMN'):
        h = branch_size(tree)
        subtree_word(tree, start, n, result)
        sizes[symbol] = sizes[symbol.lower()] = h-2
        start += 2*h
    result.extend(template_word(ROOT, sizes))
    assert 3*len(result) == comb(n//2, 2)
    return result


def split_at_root(mate):
    """Find a trivalent corner and its three rooted branches."""
    mate = tuple(mate)
    n = len(mate)
    if n < 12 or n % 6 or any(not 0 <= j < n or j == i or mate[j] != i
                              for i, j in enumerate(mate)):
        raise ValueError('Expected a matching on 6k sites with k at least two')
    for seam in range(n):
        partner = [(mate[(seam+i) % n]-seam) % n for i in range(n)]

        def parse(i, end):
            if i+3 >= end:
                raise ValueError
            j = partner[i]
            if not i < j < end:
                raise ValueError
            if j == i+3 and partner[i+1] == i+2:
                return None, j+1
            first, k = parse(i+1, j)
            second, k = parse(k, j)
            if k != j:
                raise ValueError
            return (first, second), j+1

        try:
            k, trees = 0, []
            for _ in range(3):
                tree, k = parse(k, n)
                trees.append(tree)
            if k == n:
                return seam, trees
        except ValueError:
            continue
    raise ValueError('No primitive trivalent corner in this matching')


def halfturn_word(mate):
    """Sort the labeled half-turn times this matching in h(h-1)/3 turns."""
    seam, trees = split_at_root(mate)
    n = len(mate)
    conjugator = list(shifted(forest_word(trees), seam, n))
    return conjugator + list(shifted(undo(conjugator), n//2, n))


def diagram(trees):
    mate = []

    def append(tree):
        start = len(mate)
        if tree is None:
            mate.extend(start+i for i in (3, 2, 1, 0))
            return
        mate.append(-1)
        for child in tree:
            append(child)
        mate[start] = len(mate)
        mate.append(start)

    for tree in trees:
        append(tree)
    return mate


@cache
def branch_shapes(internal):
    if internal == 0:
        return (None,)
    return tuple((left, right) for i in range(internal)
                 for left in branch_shapes(i) for right in branch_shapes(internal-1-i))


def verify():
    # Check the exact polynomial weights, including nonempty lists on both
    # sides of every residual double. The degrees are at most two.
    for template, classes in [(BRANCH, 'LRMS'), (ROOT, 'LRMSNT')]:
        for widths in product((0, 3, 6), repeat=len(classes)):
            sizes = {c: k for name, k in zip(classes, widths) for c in (name, name.lower())}
            u = [widths[i]+widths[i+1] for i in range(0, len(widths), 2)]
            h = [2+x for x in u]
            goal = h[0]*h[1]+sum(h)+1 if template == BRANCH else sum(
                a*b for i, a in enumerate(h) for b in h[i+1:])+3
            word = template_word(template, sizes)
            assert 3*len(word) == goal
            n = sum(sizes.get(c, 1) for c in template[0])
            source, labels = [], {}
            for c in template[0]:
                labels[c] = list(range(len(source), len(source)+sizes.get(c, 1)))
                source.extend(labels[c])
            for step in word:
                assert abs(step) <= n-3
                turn(source, step)
            assert source == [v for c in template[1] for v in labels[c]]

    checked = total = 0
    rng = Random(432)
    def physical(trees):
        nonlocal checked, total
        mate = diagram(trees)
        n = len(mate)
        shift = rng.randrange(n)
        mate = [(mate[(i+shift) % n]-shift) % n for i in range(n)]
        word = halfturn_word(mate)
        source = [(j+n//2) % n for j in mate]
        for step in word:
            turn(source, step, cyclic=True)
        assert source == list(range(n)) and 3*len(word) == (n//2)*(n//2-1)
        checked += 1
        total += len(word)

    for extra in range(6):
        for i in range(extra+1):
            for j in range(extra+1-i):
                for trees in product(branch_shapes(i), branch_shapes(j), branch_shapes(extra-i-j)):
                    physical(trees)
    for size in (8, 17, 30):
        forest = [None, None, None]
        for _ in range(size):
            index = rng.randrange(3)
            tree = forest[index]
            forest[index] = (None, tree) if rng.randrange(2) else (tree, None)
        physical(forest)
    print(f'Checked both symbolic templates at 810 packet-size choices and '
          f'{checked} complete physical words, totaling {total:,} turns.')


if __name__ == '__main__':
    verify()
