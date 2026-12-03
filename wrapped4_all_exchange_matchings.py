"""Complete the sharp bound for arbitrary matchings of the nine-site bins."""

from random import Random

from verify_exchange_matchings import noncrossing, separated
from verify_mobile_triples import check_ranks, compatible_ranks, merge_exchanges, substitute
from verify_triple_tiles import turn
from wrapped4_exchange_intervals import (
    HARD, ExchangePrices, adjacent_pairs, guarded_pairs, inverse_key, local,
    matching_relative, quotas, shifted,
)
from wrapped4_intervals import physical_word


def ranked(tile):
    return tile, compatible_ranks(tile)


def attach(host, d, child):
    if child is None:
        return host
    tile, ranks = host
    inside, inner_ranks = child
    result = substitute(tile, ranks, d, inside, inner_ranks)
    check_ranks(*result)
    return result


def concatenate_ranked(tiles):
    if not tiles:
        return None
    current = tiles[0]
    for other in tiles[1:]:
        current = attach(current, len(current[0][0]), other)
    return current


def centered_core(bank, joint, paired, keys, sequence):
    if not sequence:
        return None
    for pos, name in enumerate(sequence):
        if keys[name] in HARD:
            continue
        end = sequence.index(name, pos+1)
        inside = centered_core(bank, joint, paired, keys, sequence[pos+1:end])
        outside = centered_core(bank, joint, paired, keys, sequence[:pos]+sequence[end+1:])
        single = attach(ranked(local(bank, joint, keys[name], 9)), 9, inside)
        return attach(outside, 9*pos, single) if outside else single

    remaining = list(sequence)
    gaps = [[] for _ in range(len(remaining)+1)]
    while len(remaining) >= 4:
        for j in range(len(remaining)-3):
            a, b, c, d = remaining[j:j+4]
            nested = a == d and b == c
            if nested or (a == b and c == d):
                other = b if nested else c
                tile = ranked(paired[nested][keys[a][0], keys[other][0]])
                for k in (3, 2, 1):
                    tile = attach(tile, 9*k, concatenate_ranked(gaps[j+k]))
                gaps[j:j+5] = [gaps[j]+[tile]+gaps[j+4]]
                del remaining[j:j+4]
                break
        else:
            raise AssertionError("A noncrossing forest has a removable pair of chords.")
    if remaining:
        assert len(remaining) == 2 and remaining[0] == remaining[1]
        tile = ranked(local(bank, joint, keys[remaining[0]], 9))
        tile = attach(tile, 9, concatenate_ranked(gaps[1]))
        return concatenate_ranked(gaps[0]+[tile]+gaps[2])
    return concatenate_ranked(gaps[0])


def crosses(lhs, rhs):
    a, b = lhs
    c, d = rhs
    return a < c < b < d or c < a < d < b


def center_sequence(chords, core):
    return [idx for _, idx in sorted((v, j) for j in core for v in chords[j])]


def ordinary_word(bank, joint, paired, chords, keys, b):
    r = len(keys)
    n = 18*r
    if b > n//2:
        keys_i = [inverse_key(k) for k in keys]
        word = ordinary_word(bank, joint, paired, chords, keys_i, n-b)
        # R_b sigma is conjugate, by R_b, to the inverse of R_{-b} sigma^{-1}.
        return list(shifted([-v for v in reversed(word)], b, n))
    leftover = {i for i, key in enumerate(keys) if key in joint}
    for i in range(r):
        if i not in leftover:
            continue
        j = next((j for j in sorted(leftover) if crosses(chords[i], chords[j])), None)
        if j is not None:
            leftover.difference_update((i, j))
    if not leftover:
        tile = separated(bank, chords, keys, b)
        return physical_word(tile)

    center = b == 9*r
    cut = 0
    offsets = [9]*r
    anchor = None
    if not center:
        seq = center_sequence(chords, leftover)
        anchor = next(a for a, z in zip(seq, seq[1:]) if a == z)
        cut = chords[anchor][0]
        centered_order = []
        transformed = []
        for (l, h), key in zip(chords, keys):
            l, h = (l-cut) % (2*r), (h-cut) % (2*r)
            if l > h:
                l, h = h, l
                i, j, a, z = key
                key = j, i, z, a
            centered_order.append((l, h))
            transformed.append(key)
        chords, keys = centered_order, transformed
        order = [anchor]+[i for i in range(r) if i != anchor]
        for idx, e in zip(order, quotas(r, b)):
            offsets[idx] = e
        leftover = {i for i in leftover if offsets[i] == 9}
    core = centered_core(bank, joint, paired, keys, center_sequence(chords, leftover))
    if anchor is not None:
        core = attach(ranked(local(bank, joint, keys[anchor], offsets[anchor])), 18, core)
        leftover.add(anchor)
    tile, ranks = core
    check_ranks(tile, ranks)
    core_bins = sorted(v for j in leftover for v in chords[j])
    outside = [j for j in range(r) if j not in leftover]
    full = merge_exchanges(bank, tile, core_bins, [chords[j] for j in outside],
                           [keys[j] for j in outside], [offsets[j] for j in outside], n)
    assert full[0] == matching_relative(chords, keys) and full[1] == b
    return list(shifted(physical_word(full), 9*cut, n))


def verify():
    bank = ExchangePrices()
    exceptions = bank.census()
    joint = adjacent_pairs(exceptions)
    paired = [guarded_pairs(), guarded_pairs(True)]
    for key in joint:
        assert inverse_key(key) in joint and (key[1], key[0], key[3], key[2]) in joint
        for e in range(3, 10):
            tile = local(bank, joint, key, e)
            check_ranks(tile, compatible_ranks(tile))
            assert len(tile[2])+len(tile[3]) <= (28 if e == 9 else 27)
    exceptional = sorted(joint)
    hard = sorted(HARD)
    rng = Random(220436)
    turns = count = 0
    for rep in range(165):
        r = rng.randint(2, 9)
        if rep % 3:
            chords = noncrossing(list(range(2*r)), rng)
        else:
            sites = list(range(2*r))
            rng.shuffle(sites)
            chords = [tuple(sorted(p)) for p in zip(sites[::2], sites[1::2])]
        keys = [rng.choice(hard if rng.randrange(2) else exceptional) for _ in chords]
        if rep % 4 == 0:
            keys[rng.randrange(r)] = (0, 1, 0, 3)
        for b in (9*r, 9*r-1-rng.randrange(2), rng.randrange(3*r, 15*r+1)):
            state = [(x+b) % (18*r) for x in matching_relative(chords, keys)]
            word = ordinary_word(bank, joint, paired, chords, keys, b)
            for m in word:
                turn(state, m, True)
            assert state == list(range(18*r)) and len(word) <= 27*r*r+1
            turns += len(word)
            count += 1
    print('All 202 exceptional orders admit complementary ranks at seven quotas.')
    print(f'{count} complete words on arbitrary and nested matchings, {turns} verified turns')


if __name__ == '__main__':
    verify()
