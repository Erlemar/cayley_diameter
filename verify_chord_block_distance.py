"""Check exact block distances and interval insertions for the chord theorem."""
from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_chord_branches import diagram, forest_word, halfturn_word
from wrapped4_contract_triples import compile_word
from wrapped4_general import outgoing_counts, undo
from wrapped4_intervals import check, common_cut, insert_many
from wrapped4_permuted_blocks import local_six


def object_order(k, rng, maximal):
    objects = [[0]] + [list(range(1+3*i, 4+3*i)) for i in range(k)]
    rng.shuffle(objects)
    source = [v for block in objects for v in block]
    starts = [source.index(block[0]) for block in objects if len(block) == 3]
    if maximal:
        objects.reverse()
    else:
        rng.shuffle(objects)
    target = [v for block in objects for v in block]
    return [target.index(v) for v in source], starts


def check_blocks(trees, k, rng, maximal):
    mate = diagram(trees)
    m, r = len(mate), 3*k+1
    h = m//2
    coarse = [j-h if i < j else j+h for i, j in enumerate(mate)]
    core_word = halfturn_word(mate)
    assert apply_affine(coarse, core_word) == list(range(m))
    fine, starts = [], []
    expected = r*r*h*(h-1)
    for i, v in enumerate(coarse):
        local, slots = object_order(k, rng, maximal)
        fine.extend(r*v+j for j in local)
        starts.extend(r*i+j for j in slots)
        expected += sum(a > b for j, a in enumerate(local) for b in local[j+1:])
    n = len(fine)
    displacements = [v-i for i, v in enumerate(fine)]
    assert sum(displacements) == 0 and max(displacements)-min(displacements) <= n-2
    assert sum(outgoing_counts(fine)) == expected
    word, excess, _ = compile_word(fine, starts, core_word)
    assert 3*len(word) == expected and excess == 0 and apply_affine(fine, word) == list(range(n))
    if maximal:
        assert expected == r*r*h*h-(3*r-2)*h
    return len(word)


def check_insertions(trees, locals_at_center, rng):
    mate = diagram(trees)
    h = len(mate)//2
    word = forest_word(trees)
    host = tuple(mate), h, word, undo(word)
    assert all(common_cut(host, d) for d in range(2*h+1))
    attachments = []
    for cut in rng.sample(range(2*h), rng.randrange(1, 7)):
        quota = rng.choice((0, 3, 6))
        if quota == 3:
            tile = rng.choice(locals_at_center)
        else:
            front = [rng.choice((-3, -2, -1, 1, 2, 3)) for _ in range(rng.randrange(5))]
            relative = tuple(apply_affine(list(range(6)), undo(front)))
            tile = relative, quota, front, ()
        attachments.append((cut, tile))
    permutation, b, front, back = grown = insert_many(host, attachments)
    check(grown)
    local_charge = sum(3*(len(f)+len(g))-e*(len(p)-e) for _, (p, e, f, g) in attachments)
    assert 3*(len(front)+len(back)) == b*(len(permutation)-b)-h+local_charge
    return len(front)+len(back)


if __name__ == '__main__':
    rng = Random(437)
    local = list(local_six().values())
    total_blocks = total_insertions = 0
    for iteration in range(36):
        trees = [None]*3
        for _ in range(iteration % 4):
            i = rng.randrange(3)
            trees[i] = (None, trees[i])
        total_blocks += check_blocks(trees, iteration % 3+1, rng, iteration % 2 == 0)
        total_insertions += check_insertions(trees, local, rng)
    print(f'Replayed 36 block permutations in {total_blocks:,} turns and '
          f'36 arbitrary interval insertions in {total_insertions:,} turns.')
