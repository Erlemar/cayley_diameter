"""Sort independent triple orders using successive overlapping nine-site intervals."""
from itertools import product
from random import Random

from verify_five_run_steps import replay as replay_raw
from wrapped4_bin_offsets import short
from wrapped4_general import minimum_lift, shifted
from wrapped4_intervals import physical_word
from wrapped4_triple_tiles import MIRRORS, UNITS, labels, parity
from wrapped4_triple_inflation import adjacent_distance, inflate, sorting_word as ordered_word
from wrapped4_twisted_triples import coarse_exchanges, exchange, replay


PAIRS = tuple(product(range(6), repeat=2))


def preparations():
    words = {}
    for k in (2, 3):
        for s in product(range(6), repeat=k):
            w = tuple(physical_word(short(s, 0)))
            assert all(1 <= abs(z) <= 3*k-3 for z in w)
            replay_raw(labels(s), w)
            words[s] = w
    return words


def difference(source, target):
    # Applying the sorting word of target^{-1} source changes source to target.
    return UNITS.index(tuple(UNITS[target].index(x) for x in UNITS[source]))


def transition_tables(words):
    diff = tuple(tuple(difference(i, j) for j in range(6)) for i in range(6))
    initial = [tuple(len(words[diff[a][x], diff[b][y]]) for x, y in PAIRS) for a, b in PAIRS]
    fees = tuple(tuple(tuple(len(words[r, diff[s][x], diff[a][y]]) for r, s in PAIRS)
                       for x, y in PAIRS) for a in range(6))
    return initial, fees


def automaton(initial, fees, words):
    vectors = list(initial)
    index = {row: i for i, row in enumerate(vectors)}
    assert len(index) == len(PAIRS) and all(min(v) == 0 for v in vectors)
    edges = []
    for v in vectors:
        row = []
        for costs in fees:
            extended = tuple(min(x+y for x, y in zip(v, column)) for column in costs)
            increment = min(extended)
            normalized = tuple(x-increment for x in extended)
            if normalized not in index:
                index[normalized] = len(vectors)
                vectors.append(normalized)
            row.append((index[normalized], increment))
        edges.append(row)
    assert len(vectors) == 1632
    ending = [min(value+len(words[q]) for value, q in zip(v, PAIRS)) for v in vectors]
    return edges, ending


def verify_vectors(edges, ending):
    values = {i: 0 for i in range(len(PAIRS))}
    maxima = []
    previous = {}
    for m in range(2, 13):
        maxima.append(max(v+ending[i] for i, v in values.items()))
        if m == 11:
            previous = dict(values)
        if m == 12:
            assert values == {i: v+2 for i, v in previous.items()}
            break
        after = {}
        for i, value in values.items():
            for j, increment in edges[i]:
                offer = value+increment
                if j not in after or offer > after[j]:
                    after[j] = offer
        values = after
    assert maxima == [6,8,11,13,15,17,19,21,23,25,27]
    return maxima


def suffix_ceiling(edges, ending):
    # Maximum final fee after any further string, paying two per appended symbol.
    values = list(ending)
    while True:
        after = [max(v, *(increment-2+values[j] for j, increment in row))
                 for v, row in zip(values, edges)]
        if after == values:
            return values
        values = after


def verify_two_starts(edges, ending):
    first_future = suffix_ceiling(edges, ending)
    sizes = []
    for pivot in range(4):
        last = [cost+ending[j] for row in edges for j, cost in (row[pivot],)]
        second_future = suffix_ceiling(edges, last)
        best, pending = {}, []

        def offer(i, j, difference_in_cost, base):
            assert base+min(difference_in_cost+ending[i], last[j]) <= 1
            if base+min(difference_in_cost+first_future[i], second_future[j]) <= 1:
                return
            key = (i, j, difference_in_cost)
            if key not in best or base > best[key]:
                best[key] = base
                pending.append((key, base))

        for a, b in PAIRS:
            i, cost = edges[6*pivot+a][b]
            offer(i, 6*a+b, cost, -6)
        for (i, j, difference_in_cost), base in pending:
            if best[i,j,difference_in_cost] != base:
                continue
            for (ii, u), (jj, v) in zip(edges[i], edges[j]):
                offer(ii, jj, difference_in_cost+u-v, base+v-2)
        sizes.append(len(best))
    return sizes


def prepare_word(shape, words, initial, fees):
    values = initial[PAIRS.index(shape[:2])]
    parents = []
    for a in shape[2:]:
        trace = [min((v+c, i) for i, (v, c) in enumerate(zip(values, costs))) for costs in fees[a]]
        values = [v for v, _ in trace]
        parents.append([i for _, i in trace])
    price, state = min((v+len(words[q]), j) for j, (v, q) in enumerate(zip(values, PAIRS)))
    last = PAIRS[state]
    schedule = []
    for i in range(len(parents)-1, -1, -1):
        before = parents[i][state]
        r, s = PAIRS[before]
        x, y = PAIRS[state]
        schedule.append((i, (r, difference(s,x), difference(shape[i+2],y))))
        state = before
    x, y = PAIRS[state]
    path = list(words[difference(shape[0],x), difference(shape[1],y)])
    for start, multiplier in reversed(schedule):
        path.extend(shifted(words[multiplier], 3*start, 3*len(shape)))
    path.extend(shifted(words[last], 3*(len(shape)-2), 3*len(shape)))
    assert len(path) == price <= 2*len(shape)+3
    return path


def circular_word(shape, words, initial, fees):
    m = len(shape)
    if all(x == 5 for x in shape):
        widths = ([3] if m%2 else [])+[2]*((m-3*(m%2))//2)
        path, start = [], 0
        for k in widths:
            path.extend(shifted(words[(5,)*k], 3*start, 3*m))
            start += k
    else:
        mirror = min(shape) >= 4
        current = tuple(MIRRORS[x] for x in reversed(shape)) if mirror else shape
        first = next(i for i, x in enumerate(current) if x < 4)
        paths = []
        for at in (first, (first+1)%m):
            w = prepare_word(current[at:]+current[:at], words, initial, fees)
            paths.append(list(shifted(w, 3*at, 3*m)))
        path = min(paths, key=len)
        if mirror:
            path = [(-1 if z>0 else 1)*((3*m-abs(z)-3)%(3*m)+1) for z in path]
    assert len(path) <= 2*m+parity(shape)
    return path


def translated_checks(words, initial, fees, rng):
    from verify_scattered_bin_rotations import relative_order
    count, turns = 0, 0
    for m in (5,7,12,14,22,32,48):
        for trial in range(12):
            s = trial%3
            if trial < 3:
                y = [(i+(m-1 if s==2 else 0))%m for i in range(m)]
            elif trial < 8 and m >= 14:
                k = (m+9)//3
                assert 2*k <= m <= 3*k-7
                selected = sorted(rng.sample(range(m), k))
                e = 2 if trial%2 else k-2
                t = (m-1,0,m//2,1,(m+1)//2)[trial-3]
                y = [(x+t)%m for x in relative_order(m,selected,e)]
            else:
                y = rng.sample(range(m),m)
            shape = tuple(rng.randrange(6) for _ in y)
            ordered = inflate(y,3,s)
            unit = ordered[0] in (1,3*m-1) and all((v-i)%(3*m)==ordered[0] for i,v in enumerate(ordered))
            route = ordered_word(ordered)
            weighted = (3-s)*adjacent_distance(y)+s*adjacent_distance([(v+1)%m for v in y])
            assert len(route) == weighted+s*(3-s)+2*unit
            path = circular_word(shape,words,initial,fees)+route
            raw = [(3*v+j+s)%(3*m) for v, u in zip(y,shape) for j in UNITS[u]]
            replay_raw(raw,path)
            assert len(path) <= weighted+s*(3-s)+2*unit+2*m+parity(shape)
            if 3 <= trial < 8 and m >= 14:
                assert len(path) <= ((3*m)**2//4+4)//3
            count += 1
            turns += len(path)
    print('All destination phases', count, 'full words', turns, 'turns')


def verify():
    words = preparations()
    initial, fees = transition_tables(words)
    edges, ending = automaton(initial, fees, words)
    maxima = verify_vectors(edges, ending)
    sizes = verify_two_starts(edges, ending)
    assert sizes == [0,4,358,0]
    rng = Random(771)
    checked, turns = 0, 0
    for m in (3,4,5,9,11,12,18,27,48,75,100):
        for trial in range(13):
            alphabet = (5,) if trial == 0 else (4,5) if trial < 3 else range(6)
            shape = tuple(rng.choice(alphabet) for _ in range(m))
            word = circular_word(shape, words, initial, fees)
            if m <= 12:
                assert len(word) <= maxima[m-2]
            y = list(range(m))
            rng.shuffle(y)
            crossings = coarse_exchanges(minimum_lift(y))
            for start, _, _ in crossings:
                word.extend(shifted(exchange(0,0), 3*start, 3*m))
            assert len(word) <= 3*len(crossings)+2*m+parity(shape)
            replay(y, shape, word)
            checked += 1
            turns += len(word)
    print('Nine-site preparation, 1,632 normalized vectors, increment two from length eleven.')
    print('Preparation maxima through twelve bins', *maxima)
    print('Two cyclic starts, residual comparison states for pivots zero through three', *sizes)
    print('Full labeled replays', checked, 'physical turns', turns)
    translated_checks(words, initial, fees, rng)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
