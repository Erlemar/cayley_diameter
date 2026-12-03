"""Reduced rectangles for arbitrary ordered triples and a few unrestricted sites."""
from functools import lru_cache
from itertools import combinations, permutations, product
from random import Random

from wrapped4_general import minimum_lift, outgoing_counts, shifted
from wrapped4_rotated_scattered_packets import finish, inverted_exchange


def toll(a, b):
    if a == b == 1:
        return 14
    return 2*(a*b % 3)+6*int(min(a, b) == 1 and a*b % 3 != 0)


@lru_cache(None)
def best_rectangles(targets, widths):
    """Least excess among reduced exchanges of adjacent lists of whole groups."""
    period = len(targets)
    best = None
    for i in range(period):
        order = targets[i:]+tuple(x+period for x in targets[:i])
        sizes = widths[i:]+widths[:i]
        for a in range(1, period):
            high = min(order[:a])
            for b in range(1, period-a+1):
                if order[a+b-1] >= high:
                    break
                end = a+b
                nxt = order[a:end]+order[:a]+order[end:]
                new_sizes = sizes[a:end]+sizes[:a]+sizes[end:]
                start = min(nxt)
                cost, path = best_rectangles(tuple(x-start for x in nxt), new_sizes)
                cost += toll(sum(sizes[:a]), sum(sizes[a:end]))
                if best is None or cost < best[0]:
                    best = cost, ((i, a, b),)+path
                    if not cost:
                        return best
    if best is None:
        assert all(targets[i] < targets[i+1] for i in range(period-1))
        assert not period or targets[-1] < targets[0]+period
        return 0, ()
    return best


def assignments(width, lower):
    if not width:
        return [()]
    choices = set()
    for first in (0, 1):
        a = lower if first else width-lower
        for k in range(a+1):
            blocks = ((k, first), (width-a, 1-first), (a-k, first))
            choices.add(tuple(block for block in blocks if block[0]))
    return sorted(choices)


@lru_cache(None)
def plan(order, flags, width, lower):
    best = None
    for bands in assignments(width, lower):
        m = len(bands)
        period = len(order)+m
        targets = tuple(i-period*f for i, (_, f) in enumerate(bands))
        targets += tuple(m+i-period*f for i, f in zip(order, flags))
        sizes = tuple(k for k, _ in bands)+(1,)*len(order)
        cost, path = best_rectangles(targets, sizes)
        if best is None or cost < best[0]:
            best = cost, bands, sizes, path
    return best


def prices(s, width):
    cases = [(o, f) for o in permutations(range(s)) for f in product(range(2), repeat=s)
             if all(o[i]<o[j] or f[i]>=f[j] for i, j in combinations(range(s), 2))]
    return [max(plan(o, f, width, e)[0] for o, f in cases) for e in range(width+1)]


def source_layout(sizes):
    starts = []
    at = 0
    for k in sizes:
        starts.append(at)
        at += k
    return starts


def coordinate_chart(x, sources, b, start):
    n = len(x)
    sigma = [(x[(start+i) % n]-start-b) % n for i in range(n)]
    triples = sorted((i-start) % n for i in sources)
    assert all(i+3 <= n and sigma[i:i+3] == list(range(sigma[i], sigma[i]+3)) for i in triples)
    occupied = {j for i in triples for j in range(i, i+3)}
    singles = [i for i in range(n) if i not in occupied]
    return sigma, triples, singles


def candidates(x, sources):
    n = len(x)
    b = max(v-i for i, v in enumerate(minimum_lift(x)))
    sig = [(v-b) % n for v in x]
    fixed = sorted(i for i in sources if sig[i] == i)
    occupied = {(i+j) % n for i in sources for j in range(3)}
    singles = [i for i in range(n) if i not in occupied]
    if fixed:
        cuts = fixed
    else:
        cuts = [i for i in singles if sig[i] == i]
    assert cuts
    best = None
    for cut in cuts:
        sigma, triples, single = coordinate_chart(x, sources, b, cut)
        fs = [i for i in triples if sigma[i] == i]
        # Before either list reaches a singleton, fixed triples are in common order.
        limit = min(single+[sigma[i] for i in single], default=n)
        candidates = [i for i in fs if i+3 <= limit][:4]
        positive = {i for i, j in enumerate(sigma) if j > i}
        order = tuple(sorted(sigma[i] for i in single).index(sigma[i]) for i in single)
        for width in range(0, 3*len(candidates)+1, 3):
            donors = candidates[:width//3]
            rest = [i for i in fs if i not in donors]
            tied = [i for i in single if sigma[i] == i]
            for bits in product(range(2), repeat=len(tied)):
                selected = positive|{i for i, flag in zip(tied,bits) if flag}
                flags = tuple(int(i in selected) for i in single)
                missing = b-len(selected)
                for lower in range(missing % 3, width+1, 3):
                    pairs = (missing-lower)//3
                    if not 0 <= pairs <= len(rest):
                        continue
                    price, bands, sizes, steps = plan(order, flags, width, lower)
                    if best is None or price < best[0]:
                        use = selected|{i+k for i in rest[:pairs] for k in range(3)}
                        labels = [i+k for i in donors for k in range(3)]
                        off = 0
                        for k, flag in bands:
                            if flag:
                                use.update(labels[off:off+k])
                            off += k
                        assert len(use) == b
                        best = price, cut, sigma, b, set(triples)-set(donors), use, sizes, steps
                        if price == 0:
                            return best
    assert best is not None
    return best


def physical_word(x, sources):
    price, cut, sigma, b, full, use, sizes, steps = candidates(x,sources)
    n = len(x)
    lift = [v+b-n*int(i in use) for i, v in enumerate(sigma)]
    packets = []
    at = 0
    while at < n:
        k = 3 if at in full else 1
        p = tuple(lift[at:at+k])
        assert p == tuple(range(p[0],p[0]+k))
        packets.append(p)
        at += k
    origin = 0
    word = []
    def rotate_prefix(count):
        nonlocal origin
        origin += sum(len(p) for p in packets[:count])
        packets[:] = packets[count:]+[tuple(v+n for v in p) for p in packets[:count]]
    for i,a,bands in steps:
        indices = [j for j,p in enumerate(packets) if len(p) == 1]
        rotate_prefix(indices[sum(sizes[:i])])
        sizes = sizes[i:]+sizes[:i]
        active = [p for p in packets if len(p) == 1]
        m, end = sum(sizes[:a]), sum(sizes[:a+bands])
        word.extend(inverted_exchange(packets,active[:m],active[m:end],origin,n))
        sizes = sizes[a:a+bands]+sizes[:a]+sizes[a+bands:]
    word.extend(finish(packets,origin,n))
    return list(shifted(word,cut,n)), price


def replay(rng,s,letters):
    src_shape = [1]*s+[3]*letters
    dst_shape = src_shape.copy()
    rng.shuffle(src_shape)
    rng.shuffle(dst_shape)
    m = sum(src_shape)
    start = source_layout(src_shape)
    dest = source_layout(dst_shape)
    targets = {}
    for k in set(src_shape):
        targets[k] = [i for i,z in zip(dest, dst_shape) if z==k]
        rng.shuffle(targets[k])
    src_triples = [i for i,k in zip(start,src_shape) if k==3]
    sigma = []
    for k in src_shape:
        dest = targets[k].pop()
        sigma.extend(range(dest,dest+k))
    offset = rng.randrange(m)
    x = [(i+offset) % m for i in sigma]
    area = sum(outgoing_counts(minimum_lift(x)))
    w, predicted = physical_word(x,src_triples)
    at = x.copy()
    for move in w:
        places = [(abs(move)-1+j) % m for j in range(4)]
        values = [at[j] for j in places]
        for j,i in enumerate(places):
            at[i] = values[(j+(1 if move>0 else -1)) % 4]
    assert at == list(range(m))
    assert 3*len(w)-area <= predicted
    if s==2:
        assert predicted <= 14
        if m>=23 and m*m//4-area>=6:
            assert len(w)<=(m*m//4+4)//3
    return len(w), predicted


if __name__ == '__main__':
    expected = {0:[14],3:[14,10,10,14],6:[14,10,4,8,4,10,14],
                9:[14,10,4,8,4,4,8,4,10,14],12:[14,10,4,8,4,4,2,4,4,8,4,10,14]}
    for k,row in expected.items():
        actual = prices(2,k)
        assert actual == row
        print('two singletons, donor width', k, actual,flush=True)
    rng = Random(4919107)
    totals = {}
    for s in (2,3):
        for count in range(3,19):
            for _ in range(36):
                length, excess = replay(rng,s,count)
                words, turns, high = totals.get(s,(0,0,0))
                totals[s] = words+1, turns+length, max(excess,high)
    print('labeled words, turns, greatest certified excess',totals,flush=True)
