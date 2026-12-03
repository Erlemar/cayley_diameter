"""Check the chordwise winding classification and one-stage words on residue-one trees."""
from collections import Counter
from math import comb
from random import Random

from verify_chord_trees import dyck_pairs, mate_array, rotate
from verify_matching_starts import check_starts
from wrapped4_bridge import apply_affine, bridges, clipped_word
from wrapped4_general import outgoing_counts, shifted


def tree_word(mate):
    n = len(mate)
    h = n//2
    if h < 4 or h % 3 != 1 or any((j-i-1) % 6 for i, j in enumerate(mate) if i < j):
        raise ValueError("Every open chord must enclose a multiple of three chords.")
    origin = next(i for i in range(n)
                  if all(mate[(i+r) % n] == (i+r+1) % n for r in (0, 2, 4)))
    linear = rotate(mate, origin)
    code = [((j-i-1)//2 if i < j else h-1-(i-j-1)//2) for i, j in enumerate(linear)]
    assert code[:6] == [0, h-1]*3
    seed = next(s for s in bridges() if s.gaps == (0, 1, 1, 1))
    word = clipped_word(code, h-1, 0, seed, (0, 0))
    assert len(word) == h*(h-1)//3+2
    return list(shifted(word, origin, n))


def check_all_windings(mate):
    n = len(mate)
    h = n//2
    edges = [(i, j) for i, j in enumerate(mate) if i < j]
    for mask in range(1 << h):
        w = [0]*n
        for k, (i, j) in enumerate(edges):
            sign = 1 if mask & (1 << k) else -1
            w[i], w[j] = j+sign*h, i-sign*h
        allowed = all(c % 3 == 0 for c in outgoing_counts(w))
        if h % 3 == 1:
            expected = mask == 0 and all((j-i-1) % 6 == 0 for i, j in edges)
        elif h % 3 == 2:
            expected = mask == (1 << h)-1 and all(j == i+1 for i,j in edges)
        else:
            expected = False
        assert allowed == expected
    return 1 << h


def grow(mate, rng):
    """Attach three leaf edges at one arbitrary corner of the dual plane tree."""
    cut = rng.randrange(len(mate)+1)
    rank = [i+6*(i >= cut) for i in range(len(mate))]
    new = [0]*(len(mate)+6)
    for i,j in enumerate(mate):
        new[rank[i]] = rank[j]
    for i in range(cut, cut+6, 2):
        new[i], new[i+1] = i+1, i
    return rotate(new, rng.randrange(len(new)))


def replay(mate):
    h = len(mate)//2
    word = tree_word(mate)
    # Lifting to the actual integer targets checks the winding too.
    minimum = [j-h if i < j else j+h for i,j in enumerate(mate)]
    assert apply_affine(minimum, word) == list(range(2*h))
    return len(word)


def verify():
    windings = cases = turns = 0
    for h in range(1, 11):
        counts = Counter()
        for bits in dyck_pairs(h):
            mate = mate_array(bits, 2*h)
            if h <= 6:
                windings += check_all_windings(mate)
            if h % 3 == 1 and all((j-i-1) % 6 == 0 for i,j in enumerate(mate) if i < j):
                if h >= 4:
                    turns += replay(mate)
                    cases += 1
                    counts[check_starts(mate, True)] += 1
                else:
                    counts[False] += 1
        if h % 3 == 1:
            assert sum(counts.values()) == 2*comb(h+(h-1)//3, (h-1)//3)//(h+1)
            print(h, 'chords:', sum(counts.values()), 'qualifying matchings;', counts[False],
                  'without a first perfect turn' if h > 1 else 'singleton')
    rng = Random(446)
    for _ in range(48):
        mate = (1, 0)
        for _ in range(rng.randrange(1, 35)):
            mate = grow(mate, rng)
        turns += replay(mate)
        cases += 1
    print(windings, 'distinct labeled winding assignments;', cases, 'words and', turns, 'turns.')


if __name__ == '__main__':
    verify()
