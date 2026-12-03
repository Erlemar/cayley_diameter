"""Check the near-maximum adjacent-distance examples and the rectangle inequality (1075)--(1077)."""

from itertools import combinations, permutations


def rectangle_weight(row, col, residues):
    return -4 if col % 3 == residues[row % 3] else 2


def check_tile_prices():
    """A full three-row or three-column strip vanishes, including across a periodic seam."""
    count = 0
    for residues in permutations(range(3)):
        for i in range(3):
            for j in range(3):
                for u in range(1, 10):
                    for v in range(1, 10):
                        total = sum(rectangle_weight(i+a, j+b, residues) for a in range(u) for b in range(v))
                        assert total <= 2*(u*v % 3)
                        count += 1
    return count


def canonical_counts(sigma):
    d = [v-i for i, v in enumerate(sigma)]
    missing = sum(max(0, x) for x in d)
    # Put the lowest three fixed sites in the first band. All allowed choices give the same total.
    fixed = [i for i, x in enumerate(d) if x == 0]
    assert len(fixed) == 6
    band = [x > 0 or i in fixed[:3] for i, x in enumerate(d)]
    internal = sum(band[i] == band[j] and v > sigma[j] for i, v in enumerate(sigma)
                   for j in range(i+1, len(sigma)))
    return missing, internal


def lift_and_crossings(sigma, marks, right_marks):
    n = len(sigma)
    t = n//2
    right = {i for i, x in enumerate(sigma) if x < i} | {marks[j] for j in right_marks}
    w = [value+(t if i in right else -t) for i, value in enumerate(sigma)]
    d = [v-i for i, v in enumerate(w)]
    assert sum(d) == 0 and max(d)-min(d) == n and d.count(t) == d.count(-t) == 3
    cells = set()
    for i in range(n):
        for j in range(i+1, i+n):
            period, site = divmod(j, n)
            if w[i] > w[site]+period*n:
                cells.add((i, site))
    return right, cells


def make_relative(n, marks, nested):
    sigma = list(range(n))
    live = [i for i in sigma if i not in marks]
    partners = reversed(live) if nested else (live[i ^ 1] for i in range(len(live)))
    for i, j in zip(live, partners):
        sigma[i] = j
    return sigma


def check_examples():
    total = 0
    for r in (6, 12, 18, 36, 54):
        t, n = r+3, 2*r+6
        layouts = [tuple(range(2*r, n))]
        if r % 18 == 0:
            layouts.append(tuple(range(0, n, n//6)))
        for marks in layouts:
            separate = marks[0] == 0
            nested_missing = r*t if separate else r*r
            for nested in (False, True):
                sigma = make_relative(n, marks, nested)
                missing, internal = canonical_counts(sigma)
                expected = nested_missing if nested else r
                assert (missing, internal) == (expected, expected-r)
                for positive in combinations(range(6), 3):
                    right, cells = lift_and_crossings(sigma, marks, positive)
                    assert len(cells) == t*t-r
                    if not nested:
                        rows = sorted(right)
                        cols = sorted(set(range(n))-right)
                        holes = [(i, j) for i, x in enumerate(rows) for j, y in enumerate(cols)
                                 if (x, y) not in cells]
                        assert len(holes) == r
                        # Maximize over all six three-residue matchings.
                        best = max(-sum(rectangle_weight(i, j, perm) for i, j in holes)
                                   for perm in permutations(range(3)))
                        if separate:
                            assert best <= r
                            if positive == (0, 1, 2):
                                assert best == 0
                        else:
                            assert best == 4*r > r+3
                    total += 1
            print(f'N={n:3d}  six {"equally spaced" if separate else "consecutive"} marks: '
                  f'd2={t*t-r}, deficit={r}, paired internal=0, nested internal={nested_missing-r}')
    return total


if __name__ == '__main__':
    print('Checked residue rectangle prices:', check_tile_prices())
    print('Checked individual minimum windings:', check_examples())
