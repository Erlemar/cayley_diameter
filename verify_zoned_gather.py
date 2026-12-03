"""Check the three prefix choices used in stable gatherings with fixed intervals.

Every signed local word is replayed at its stated padding. The only imported
distance estimates are the previously certified stable-placement residue rules.
"""
from functools import cache
from itertools import permutations, product
from pathlib import Path

from verify_stable_rate import ordered_band_bound, prices
from wrapped4_bridge import rotate_linear


@cache
def residue_table():
    return prices()


@cache
def padded_prices():
    costs, paddings = {}, {}
    for line in Path(__file__).with_name('zoned_padding.txt').read_text().splitlines():
        symbols, at, *word = line.split()
        shape = tuple(int(ch, 16) for ch in symbols)
        assert sorted(shape) == list(range(len(shape))) and 0 < len(shape) <= 12
        at = int(at)
        offsets = paddings.setdefault(shape, set())
        assert 0 <= at <= 12-len(shape) and at not in offsets
        offsets.add(at)
        slots = list(range(12))
        slots[at:at+len(shape)] = [at+j for j in shape]
        inversions = sum(v > w for j,v in enumerate(shape) for w in shape[j+1:])
        for letter in word:
            rotate_linear(slots, int(letter))
        assert slots == list(range(12))
        costs[shape] = max(costs.get(shape, 0), 3*len(word)-inversions)
    assert all(len(offsets) == 13-len(shape) for shape,offsets in paddings.items())
    return costs, sum(map(len, paddings.values()))


def rectangle(height, width):
    if not height or not width or height*width % 3 == 0:
        return 0
    if min(height, width) >= 2:
        return 2*(height*width % 3)
    if height*width == 1:
        return 14
    return 8 if height*width % 3 == 1 else 10


@cache
def padded_batch(places):
    """Gather these positions to the left in the specified order."""
    k = len(places)
    sites = sorted((v, rank) for rank, v in enumerate(places))
    mid = [(sites[i][0]-sites[i-1][0]-1) % 3 for i in range(1, k)]
    first = sites[0][0]
    retain = range(first % 3, first+1, 3) if k % 3 else range(min(2, first)+1)
    best = 1000
    for lead in retain:
        if k+sum(mid)+lead > 12:
            continue
        shape = []
        blank = k
        for gap, (_, rank) in zip([lead]+mid, sites):
            shape.extend(range(blank, blank+gap))
            blank += gap
            shape.append(rank)
        best = min(best, padded_prices()[0].get(tuple(shape), 1000))
    return best


def residue_cost(residues, tail=0):
    """A tail consists of consecutive desired sites preceded by at least two blanks."""
    costs = [0]+[1000]*len(residues)
    for i in range(len(residues)):
        code = 0
        for k in range(1, min(7, len(residues)-i)+1):
            code = 3*code+residues[i+k-1]
            costs[i+k] = min(costs[i+k], costs[i]+residue_table()[k][code])
        if tail and i == len(residues)-tail:
            costs[-1] = min(costs[-1], costs[i]+2*(residues[i]*tail % 3))
    return costs[-1]


def placed_cost(positions):
    advances = [v-sum(w<v for w in positions[:j]) for j,v in enumerate(positions)]
    costs = [0]+[1000]*len(positions)
    for i in range(len(positions)):
        current = []
        code = 0
        for j in range(i, len(positions)):
            v = positions[j]
            current.append(v-sum(w<v for w in positions[:i]))
            k = j-i+1
            extra = 1000
            if k <= 7:
                code = 3*code+advances[j] % 3
                extra = residue_table()[k][code]
            if all(b == a+1 for a,b in zip(current, current[1:])):
                extra = min(extra, rectangle(current[0], k))
            extra = min(extra, padded_batch(tuple(current)))
            costs[j+1] = min(costs[j+1], costs[i]+extra)
    return costs[-1]


def layout(marks, gaps, tail, first):
    pos = [0]*len(marks)
    for label,gap in zip(marks, gaps):
        pos[label] = first
        first += 1+gap
    return pos+list(range(first, first+tail))


def check_table():
    tail_bounds = []
    for d in range(7):
        worst = max(sum(residue_cost(tuple((x+s) % 3 for x in v)) for s in range(3))
                    for v in product(range(3), repeat=d))
        assert worst % 3 == 0 and worst <= 3*(2*d+8)
        tail_bounds.append(worst//3)

    residue_cases, literal_cases = 0, 0
    maxima = []
    for d in range(7):
        row = []
        for g in (2, 3, 4):
            cap = 6*(d+(g != 3))
            worst = 0
            missing = set()
            for v in product(range(3), repeat=d):
                e = sum(residue_cost(tuple((x+s) % 3 for x in v)+(s,)*g, g)
                        for s in range(3))
                residue_cases += 1
                if e > cap:
                    missing.add(v)
                else:
                    worst = max(worst, e)
            if missing:
                for order in permutations(range(d)):
                    for gaps in product(range(3), repeat=d):
                        p = layout(order, gaps, g, 2)
                        adv = [v-sum(w<v for w in p[:j]) for j,v in enumerate(p)]
                        key = tuple((v-adv[d]) % 3 for v in adv[:d])
                        if key not in missing:
                            continue
                        actual = sum(placed_cost(layout(order, gaps, g, start)) for start in (2,3,4))
                        assert actual <= cap, (order, gaps, g, actual, cap)
                        worst = max(worst, actual)
                        literal_cases += 1
            assert worst % 3 == 0
            row.append(worst//3)
        maxima.append(row)
    print('Terminal mean allowances', maxima)
    print('Residue rows',residue_cases,'supplemented rank layouts',literal_cases,
          'padded orders',len(padded_prices()[0]),'signed words',padded_prices()[1])
    print('Unanchored mean bounds', tail_bounds)


@cache
def binary_prefix(h):
    """Largest of the least sums over the three six-fixed-site prefix choices."""
    from itertools import combinations
    from wrapped4_shuffles import local_cost

    def stable(selected):
        last = max(selected)
        bits = ''.join('0' if i in selected else '1' for i in range(last+1))
        adjacent = sum(p-j for j,p in enumerate(sorted(selected)))
        return 3*local_cost(bits)-adjacent

    span = 6+h
    assert span <= 12
    worst = 0
    for red in combinations(range(1, span-1), h):
        fixed = set(range(span))-set(red)
        cost = sum(min(stable(set(left))+stable(fixed-set(left))
                       for left in combinations(fixed, size)) for size in (2,3,4))
        worst = max(worst, cost)
    return worst


@cache
def prefix_charge(h, rate_ninths):
    """Nine times the largest prefix excess less its ordinary share, including breaks."""
    if h >= 8:
        # H(k) <= 2k+12. Each internal arrow uses up two possible exterior incidences.
        return 9*(36+24*h)
    worst = 3*binary_prefix(h)+216*h if h <= 6 else 9*(28+24*h)
    for internal in range(1, h+1):
        for front in range(internal+1):
            total = sum(ordered_band_bound(j+front)+ordered_band_bound(6-j+internal-front)
                        for j in (2,3,4))
            worst = max(worst, 3*total-rate_ninths*internal+216*(h-internal))
    if h:
        worst = max(worst, prefix_charge(h-1, rate_ninths))
    return worst


def diameter_bound(n):
    """Maximize the constructive bounds over canonical width and defect, with parity."""
    top = n*n//4
    best = (top+4)//3
    for b in range(n):
        a = n-b
        area = a*b
        ordered = ordered_band_bound(b)+ordered_band_bound(a-1)
        if area+ordered <= 3*best:
            continue
        for q in range(6, min(area, area+ordered-3*best)+1):
            m = min(2*q, n-1)
            excess = min(ordered, 14*m+14)
            if n >= 6*m+1 and min(a,b) > q+m:
                if n >= 5*m+12:
                    excess = min(excess, 11*m+3*q+14)
                if n >= 5*m+18:
                    excess = min(excess, 10*m+4*q+20)
            fixed = n-m
            if fixed >= 8 and min(a,b) >= m+4:
                h = 5*m//fixed
                excess = min(excess, 4*m+32+prefix_charge(h,18)//9)
                if fixed > 8:
                    numerator = (35*m+670+prefix_charge(h,16))*4*(fixed-8)+(a-b)**2
                    excess = min(excess, numerator//(36*(fixed-8)))
            length = (area-q+excess)//3
            length -= (length-area+q) % 2
            best = max(best, length)
    return best


if __name__ == '__main__':
    check_table()
    assert [binary_prefix(h) for h in range(7)] == [8,8,14,14,20,20,26]
    assert prefix_charge(3,18) == 690 and prefix_charge(4,16) == 924
    for n in (100,128,1000):
        print('Diameter upper bound',n,diameter_bound(n))
