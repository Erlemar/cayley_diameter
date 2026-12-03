"""Construct sharp words on arbitrary trees of protected six-site intervals."""
from collections import Counter
from itertools import product
from random import Random

from wrapped4_intervals import check, common_cut, insert_many
from wrapped4_paired_blocks import invert_word, replay, shift_word
from wrapped4_permuted_blocks import local_six


def protected_six():
    """Find every six-site order with a fully protected centered word of length at most three."""
    words = {}
    for length in range(4):
        for letters in product((-3, -2, -1, 1, 2, 3), repeat=length):
            for split in range(length+1):
                front, back = letters[:split], letters[split:]
                path = list(front)+shift_word(back, 3, 6)
                physical = replay(range(6), invert_word(path), True)
                relative = tuple((v-3)%6 for v in physical)
                if relative in words:
                    continue
                tile = relative, 3, front, back
                if all(common_cut(tile, d) for d in range(6)):
                    check(tile)
                    words[relative] = tile
    return words


def verify():
    rng = Random(12965)
    sharp = list(protected_six().values())
    local = list(local_six().values())
    counts = Counter(len(p)+len(q) for _, _, p, q in sharp)
    assert counts == {0: 1, 1: 12, 2: 24, 3: 33}
    checks = 0
    for i in range(160):
        tile = rng.choice(sharp if i%2 else local)
        cuts = [j for j in range(6) if common_cut(tile, j)]
        attachments = [(j, rng.choice(local)) for j in rng.sample(cuts, rng.randint(1, len(cuts)))]
        grown = insert_many(tile, attachments)
        check(grown)
        checks += 1
    # At every level the root is independently chosen from all 70 orders.
    for _ in range(25):
        children = rng.sample(sharp, rng.randint(3, 8))
        while len(children) > 1:
            root = rng.choice(sharp)
            k = rng.randint(2, min(6, len(children)))
            cuts = rng.sample(range(6), k)
            tile = insert_many(root, zip(cuts, children[-k:]))
            del children[-k:]
            children.append(tile)
        tile = children[0]
        check(tile)
        size = len(tile[0])
        assert tile[1] == size//2 and 3*(len(tile[2])+len(tile[3])) <= size*size//4
        checks += 1
    print('Fully protected six-site words by length:', sorted(counts.items()))
    print('Verified', checks, 'simultaneous and nested interval insertions.')


if __name__ == '__main__':
    verify()
