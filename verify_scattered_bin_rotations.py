"""Check cyclic shifts on a selected subset of triple bins with arbitrary fine orders."""
from collections import Counter
from itertools import combinations
from random import Random

from verify_four_twisted_bin_patch import order
from verify_twisted_transposition import individual_words
from wrapped4_bin_offsets import rooted, short
from wrapped4_general import minimum_lift, outgoing_counts, shifted
from wrapped4_growth import cut_bounds, envelope
from wrapped4_intervals import concatenate, insert_physical_many, physical_word
from wrapped4_triple_tiles import UNITS
from wrapped4_twisted_triples import replay, separate_word


def relative_order(m, sites, e):
    sigma = list(range(m))
    for j, site in enumerate(sites):
        sigma[site] = sites[j-e]
    return sigma


def check_coarse():
    count = 0
    for m in range(3, 12):
        for k in range(2, m+1):
            for other in combinations(range(1, m), k-1):
                sites = (0,)+other
                for e in range(1, k):
                    sigma = relative_order(m, sites, e)
                    for t in range(m):
                        y = [(x+t) % m for x in sigma]
                        actual = sum(outgoing_counts(minimum_lift(y)))
                        if e <= t <= m-k+e:
                            assert actual == t*(m-t)-e*(k-e)
                        else:
                            deficit = m*m//4-actual
                            assert deficit >= e*(k-e)*(m-k)**2//(k*k)
                            if k == 2*e:
                                assert deficit >= (m-k)**2//4+min(t,m-t)**2
                        count += 1
    return count


def offsets(gaps, total):
    j = [g % 2 for g in gaps]
    odd = sum(j)
    if abs(total) <= odd:
        needed = (odd-total)//2
        for i, x in enumerate(j):
            if x and needed:
                j[i] = -1
                needed -= 1
    else:
        needed = abs(total)-odd
        for i, size in enumerate(gaps):
            more = min(needed, size-j[i])
            j[i] += more
            needed -= more
        if total < 0:
            j = [-z for z in j]
    assert not needed and sum(j) == total
    assert all(abs(z) <= size and (size-z) % 2 == 0 for size, z in zip(gaps, j))
    return j, abs(total) <= odd


def small_widths(size):
    return ([3] if size % 2 else [])+[2]*((size-3*(size%2))//2)


def gap_tile(shape, j):
    size = len(shape)
    if size == 1:
        assert shape == (0,) and abs(j) == 1
        return (0, 1, 2), 3*((size-j)//2), (), ()
    if abs(j) <= 1:
        return rooted(shape, (size-j)//2)
    tiles = []
    at = 0
    for width in small_widths(abs(j)):
        sigma, _, front, back = short(shape[at:at+width], 0)
        tiles.append((sigma, 0 if j > 0 else 3*width, front, back))
        at += width
    if at < size:
        tiles.append(rooted(shape[at:], (size-at)//2))
    return concatenate(tiles)


def compatible(gaps, e, t, initial, singles):
    k, m = len(gaps), len(initial)
    js, centered = offsets(gaps, m-2*t-(k-2*e))
    sites = [gaps[-1]]
    for width in gaps[:-1]:
        sites.append(sites[-1]+1+width)
    sigma = relative_order(m, sites, e)
    shape = list(initial)
    prefix = []
    for site, size in zip(sites, gaps):
        neighbor = (site+1) % m
        if centered and size == 1:
            pair = short((shape[site], shape[neighbor]), 0)
            prefix.extend(shifted(physical_word(pair), 3*site, 3*m))
            shape[site] = shape[neighbor] = 0
        elif centered:
            prefix.extend(shifted(singles[shape[site]], 3*site, 3*m))
            shape[site] = 0
        elif size == 1:
            prefix.extend(shifted(singles[shape[neighbor]], 3*neighbor, 3*m))
            shape[neighbor] = 0

    active = tuple(shape[s] for s in sites)
    host = []
    if not centered:
        start = 0
        for size in small_widths(k):
            part = short(active[start:start+size], 0)
            host.extend(shifted(physical_word(part), 3*start, 3*k))
            start += size
        assert len(host) <= 3*k
    bounds = envelope(3*k, host)
    intervals = []
    for i, (site, size, j) in enumerate(zip(sites, gaps, js)):
        cut = 3*((i+1) % k)
        lo, hi = cut_bounds(bounds, cut)
        assert cut+3*e-3*k <= lo <= hi <= cut+3*e
        if size:
            part = tuple(shape[(site+z+1) % m] for z in range(size))
            tile = gap_tile(part, j)
            q = tile[1]//3
            assert size-2*q == j
            assert len(tile[2])+len(tile[3])-3*q*(size-q) <= 3*abs(j)+2
            intervals.append((cut, tile))
    core = order(tuple((i-e) % k for i in range(k)), active)
    source, body = insert_physical_many(core, 3*e, host, intervals)
    y = [(a+t) % m for a in sigma]
    assert source == list(order(y, shape))
    path = prefix+body
    assert len(path) <= ((3*m)**2//4+4)//3
    replay(y, initial, path)
    return centered, len(path)


def verify():
    print('Exact adjacent-distance controls', check_coarse(), flush=True)
    rng = Random(767)
    singles = individual_words()
    counts = Counter()
    for trial in range(180):
        k = rng.randrange(10, 25)
        legal = [e for e in range(2, k-1)
                 if 3*e*(k-e) >= max(7*k, 5*k+3*abs(k-2*e)+2)]
        assert legal
        e = rng.choice(legal)
        population = (0, 1, 2, 3, 4) if trial % 3 else (0, 1)
        gaps = tuple(rng.choice(population) for _ in range(k))
        m = k+sum(gaps)
        if trial % 5 == 0:
            t = e+sum(gaps)//2
        elif trial % 5 == 1:
            t = e if trial % 2 else m-k+e
        else:
            t = rng.randrange(m)
        shape = tuple(rng.randrange(6) for _ in range(m))
        if e <= t <= m-k+e:
            centered, length = compatible(gaps, e, t, shape, singles)
            counts['centered' if centered else 'unbalanced'] += 1
        else:
            if e*(k-e)*(m-k)**2 < k*k*(m-1):
                continue
            positions = [gaps[-1]]
            for size in gaps[:-1]:
                positions.append(positions[-1]+size+1)
            sigma = relative_order(m, positions, e)
            y = [(x+t) % m for x in sigma]
            lift = minimum_lift(y)
            assert m*m//4-sum(outgoing_counts(lift)) >= m-1
            word = separate_word(lift, shape)
            replay(y, shape, word)
            length = len(word)
            assert length <= ((3*m)**2//4+4)//3
            counts['exterior'] += 1
        counts['turns'] += length
    assert min(counts[x] for x in ('centered', 'unbalanced', 'exterior')) > 10
    print('Complete labeled words', dict(counts), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
