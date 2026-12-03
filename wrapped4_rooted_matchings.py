"""Perfect linear words at a prescribed seam and their nested compositions."""
from math import comb
from random import Random

from verify_chord_trees import generated, rotate
from verify_triple_tiles import turn
from wrapped4_bridge import apply_affine
from wrapped4_chord_branches import branch_size, diagram, split_at_root, subtree_word
from wrapped4_general import shifted, undo
from wrapped4_intervals import check, common_cut
from wrapped4_matching_packets import endpoints, matching_relabeling


# The four different rooted contours of three two-chord terminal branches.
SIX = {
    '10b6543a9872': (2, 6, -5, 2, -5),
    '32107654ba98': (3, 7, -6, 3, -6),
    '9432187650ba': (-8, -4, 5, -8, 5),
    'ba5432987610': (1, 5, -4, 1, -4),
}


def mate_of_names(names):
    mate = [0]*len(names)
    for i,j in endpoints(names).values():
        mate[i], mate[j] = j, i
    return mate


def primitive(mate):
    """Return the rooted mate array and a perfect relabeling using linear turns."""
    n = len(mate)
    seam, trees = split_at_root(mate)
    assert seam <= 3
    prefix = []
    objects = []
    widths = {}
    at = seam
    for j, tree in enumerate(trees):
        k = branch_size(tree)
        if tree is not None:
            assert at+2*k <= n
            subtree_word(tree, at, n, prefix)
        x, y, packet = ('x', j), ('y', j), ('p', j)
        head = []
        if k > 2:
            widths[packet] = k-2
            head.append(packet)
        objects.extend(head+[x,y]+head+[y,x])
        at = (at+2*k) % n
    # The specified seam cuts between objects. Only a terminal branch can straddle it.
    site = seam
    for j, name in enumerate(objects):
        if site == 0:
            break
        site = (site+widths.get(name, 1)) % n
    assert site == 0
    layout = objects[j:]+objects[:j]
    core = mate_of_names([v for v in layout if v not in widths])
    key = ''.join(format(i, 'x') for i in core)
    _, end = matching_relabeling(layout, widths, SIX[key])
    word = prefix+end
    assert 3*len(word) == comb(n//2, 2)
    return tuple(mate), word


def insert(parent, children):
    """Insert any number of rooted child diagrams in specified parent gaps."""
    host, host_word = parent
    if any(not 0 <= cut <= len(host) for cut in children):
        raise ValueError("A gap is an integer between zero and the host width.")
    n = len(host)+sum(len(mate) for mate, _ in children.values())
    labels, objects, widths, prefix = [], [], {}, []
    for cut in range(len(host)+1):
        if cut in children:
            mate, word = children[cut]
            h = len(mate)//2
            if h == 0 or h % 3:
                raise ValueError("Child halves must have positive three-divisible length.")
            prefix.extend(shifted(word, len(labels), n))
            labels.extend((cut, min(i,j)) for i,j in enumerate(mate))
            packet = ('child', cut)
            widths[packet] = h
            objects.extend((packet, packet))
        if cut < len(host):
            chord = ('host', min(cut, host[cut]))
            objects.append(chord)
            labels.append(chord)
    _, end = matching_relabeling(objects, widths, host_word)
    return tuple(mate_of_names(labels)), prefix+end


def replay(result, all_cuts=False):
    mate, word = result
    n = len(mate)
    h = n//2
    assert 3*len(word) == comb(h, 2)
    names = [min(i,j) for i,j in enumerate(mate)]
    for move in word:
        turn(names, move)
    assert names[:h] == names[h:]
    chart = mate, h, word, undo(word)
    check(chart)
    if all_cuts:
        assert all(common_cut(chart, d) for d in range(n+1))
    w = [j-h if i < j else j+h for i,j in enumerate(mate)]
    full = list(word)+list(shifted(undo(word), h, n))
    assert apply_affine(w, full) == list(range(n))
    return len(full)


def verify():
    rng = Random(447)
    turns = cases = 0
    by_size = {}
    for h in (6, 9, 12, 15, 18):
        by_size[h] = sorted(generated(h))
        for mate in by_size[h]:
            turns += replay(primitive(mate), all_cuts=h <= 9)
            cases += 1
    assert set(SIX) == {''.join(format(i, 'x') for i in mate) for mate in by_size[6]}
    trees = [None]*3
    for i in range(12):
        j = rng.randrange(3)
        trees[j] = (trees[j], None)
    big = diagram(trees)
    for j in range(len(big)):
        turns += replay(primitive(rotate(big, j)))
        cases += 1
    nested = 0
    for _ in range(48):
        def core():
            return primitive(rng.choice(by_size[rng.choice((6, 9))]))
        parent = core()
        children = {d: core() for d in rng.sample(range(len(parent[0])+1), 2)}
        at = rng.choice(list(children))
        child = children[at]
        children[at] = insert(child, {rng.randrange(len(child[0])+1): core()})
        turns += replay(insert(parent, children))
        nested += 1
    print(cases, 'primitive prescribed-seam words;', nested, 'nested words;', turns, 'turns.')


if __name__ == '__main__':
    verify()
