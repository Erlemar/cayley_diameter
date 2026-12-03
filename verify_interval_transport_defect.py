"""Exact minimum of footrule minus inversions for prescribed interval transfer counts."""

from itertools import combinations, permutations
from math import comb, prod
from random import Random

from verify_interval_target_extrema import fast_defect


def owners(widths):
    return tuple(i for i, width in enumerate(widths) for _ in range(width))


def transfers(p, block, count):
    table = [0] * (count * count)
    for i, v in enumerate(p):
        table[count * block[i] + block[v]] += 1
    return tuple(table)


def minimum(table, k):
    """Evaluate (621) using rectangle sums for the four distinct end blocks."""
    rows = [table[k*i:k*(i+1)] for i in range(k)]
    moved = sum(table) - sum(rows[i][i] for i in range(k))
    signed = [sum(rows[j][i] - rows[i][j] for j in range(i)) for i in range(k)]
    crossings = 0
    for matrix in (rows, list(zip(*rows))):
        prefix = [[0] * (k + 1) for _ in range(k + 1)]
        for i, row in enumerate(matrix):
            row_sum = 0
            for j, x in enumerate(row):
                row_sum += x
                prefix[i+1][j+1] = prefix[i][j+1] + row_sum
        for i in range(k):
            for j in range(i + 2, k - 1):
                # Second arrow starts strictly between i and j and ends after j.
                inside = (prefix[j][k] - prefix[i+1][k]
                          - prefix[j][j+1] + prefix[i+1][j+1])
                crossings += matrix[i][j] * inside
    numerator = moved + sum(t*t for t in signed)
    assert numerator % 2 == 0
    return numerator // 2 + crossings


def attainer(table, k):
    """Place the left-going ends first and make every cell order decreasing."""
    outgoing = {}
    incoming = {}
    start = 0
    p = [-1] * sum(table)
    for i in range(k):
        diagonal = table[k*i+i]
        for site in range(start, start + diagonal):
            p[site] = site
        row_site = col_site = start + diagonal
        for j in (*range(i-1, -1, -1), *range(k-1, i, -1)):
            size = table[k*i+j]
            outgoing[i, j] = range(row_site, row_site + size)
            row_site += size
            size = table[k*j+i]
            incoming[j, i] = range(col_site, col_site + size)
            col_site += size
        assert row_site == col_site
        start = row_site
    for key, source in outgoing.items():
        target = incoming[key]
        assert len(source) == len(target)
        for i, j in zip(source, reversed(target)):
            p[i] = j
    assert sorted(p) == list(range(len(p)))
    return tuple(p)


def flux_cuts(n):
    return [(a, b, c, (1 << b) - (1 << a), (1 << c) - (1 << b))
            for a, b, c in combinations(range(n), 3)]


def maximum_flux(p, cuts):
    prefix = [0]
    for v in p:
        prefix.append(prefix[-1] | (1 << v))
    return max(abs(((prefix[a] ^ prefix[b]) & second).bit_count()
                   - ((prefix[b] ^ prefix[c]) & first).bit_count())
               for a, b, c, first, second in cuts)


def all_widths(n):
    for parts in range(1, n + 1):
        for cuts in combinations(range(1, n), parts - 1):
            yield tuple(b-a for a, b in zip((0, *cuts), (*cuts, n)))


def exhaustive():
    boards = arrangements = matrices = 0
    for n in range(3, 9):
        cuts = flux_cuts(n)
        cache = {p: (fast_defect(p), maximum_flux(p, cuts))
                 for p in permutations(range(n))}
        boards += len(cache)
        for widths in all_widths(n):
            k = len(widths)
            if n == 8 and k != 3:
                continue
            block = owners(widths)
            best = {}
            for p, (q, _) in cache.items():
                key = transfers(p, block, k)
                record = best.setdefault(key, [None, 0, None])
                if record[0] is None or q < record[0]:
                    record[:] = [q, 1, record[0]]
                elif q == record[0]:
                    record[1] += 1
                elif record[2] is None or q < record[2]:
                    record[2] = q
            arrangements += len(cache)
            matrices += len(best)
            for key, (q, count, runner_up) in best.items():
                witness = attainer(key, k)
                assert transfers(witness, block, k) == key
                assert q == minimum(key, k) == fast_defect(witness)
                assert count == prod(comb(w, key[k*i+i]) for i, w in enumerate(widths))
                assert runner_up == (q+1 if max(widths) >= 2 else None)
        h = n // 2
        for p in cache:
            values = [cache[tuple((v-b) % n for v in p)] for b in range(n)]
            adjacent = max(b*(n-b) - q for b, (q, _) in enumerate(values))
            flux = values[h][1]
            assert all(abs(flux-t) <= 2*abs(b-h) for b, (_, t) in enumerate(values))
            e = n % 2
            delta = h*(n-h) - adjacent
            assert max(0, flux - 2*e)**2 <= 6*delta
            adjustment = max(0, 26-45*e)
            for b, (q, _) in enumerate(values):
                if b*(n-b)-q == adjacent:
                    j = min(abs(b-h), abs(b-h-e))
                    rhs = 2*max(0, 45*(flux-2*e)-adjustment)**2 - 3*adjustment**2
                    assert 12*45*(45*delta-26*j) >= rhs
    print('Permutations', boards, 'permutation/partition pairs', arrangements,
          'different transfer tables over the partitions', matrices)


def larger():
    rng = Random(621)
    total = 0
    for n in (12, 21, 33, 60, 101, 240):
        for _ in range(24):
            p = list(range(n))
            rng.shuffle(p)
            k = rng.randint(2, min(18, n))
            cuts = (0, *sorted(rng.sample(range(1, n), k-1)), n)
            widths = tuple(b-a for a, b in zip(cuts, cuts[1:]))
            block = owners(widths)
            key = transfers(p, block, k)
            witness = attainer(key, k)
            opt = minimum(key, k)
            assert fast_defect(witness) == opt and transfers(witness, block, k) == key
            assert opt <= fast_defect(p) <= opt + sum(w*(w-1) for w in widths)
            for origin in range(k):
                rotated = tuple(key[k*((i+origin) % k) + (j+origin) % k]
                                for i in range(k) for j in range(k))
                assert minimum(rotated, k) == opt
            total += 1
    print('Larger transfer tables, attaining permutations and cyclic changes of origin', total)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    exhaustive()
    larger()
