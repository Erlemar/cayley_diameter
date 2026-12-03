"""Construct sorting words for a binary affine inversion code of any height.

Clip off a multiple of three and compile the remaining one or two passes on
eight or ten physical cells. Four spare zeros suffice in residue one and
two spare zeros suffice in residue two throughout the conjectured domain.
"""

from collections import deque
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import random

from wrapped4_alternating import perfect_finish
from wrapped4_bridge import apply_affine, binary_source, compatible_word
from wrapped4_general import insert_left, outgoing_counts, shifted


@lru_cache(None)
def local_words():
    root = bytes(range(8))
    words = {root: ()}
    queue = deque([root])
    while queue:
        state = queue.popleft()
        for i in range(5):
            a = state[i:i+4]
            for m, block in ((i+1, a[1:] + a[:1]), (-i-1, a[3:] + a[:3])):
                child = state[:i] + block + state[i+4:]
                if child not in words:
                    words[child] = words[state] + (m,)
                    queue.append(child)
    table = {}
    for width in range(1, 8):
        choices = range(3) if width <= 6 else range(2)
        for part in product(choices, repeat=width):
            state = list(root)
            for j in reversed(range(width)):
                state.insert(j + part[j], state.pop(j))
            table[part] = words[bytes(state)]
    return table


@lru_cache(None)
def local_charges():
    return {a: 3*len(word)-sum(a) for a, word in local_words().items()}


@lru_cache(None)
def extended_words():
    """Add all pure height-two steps with up to eight heads on ten slots."""
    root = bytes(range(10))
    ball = {root: ()}
    front = [root]
    for _ in range(3):
        following = []
        for state in front:
            for i in range(7):
                a = state[i:i+4]
                for m, block in ((i+1, a[1:]+a[:1]), (-i-1, a[3:]+a[:3])):
                    child = state[:i]+block+state[i+4:]
                    if child not in ball:
                        ball[child] = ball[state]+(m,)
                        following.append(child)
        front = following
    inverses = [(bytes(b.index(j) for j in root), word) for b, word in ball.items()]
    table = dict(local_words())
    for a in product((0,2), repeat=8):
        target = list(root)
        for i in reversed(range(8)):
            target.insert(i+a[i],target.pop(i))
        rename = bytes.maketrans(root,bytes(target))
        candidates = [(ball[left]+right) for inverse, right in inverses
                      if (left := inverse.translate(rename)) in ball]
        word = min(candidates, key=len)
        for width in range(1,9):
            if not any(a[width:]):
                table[a[:width]] = word
    return table


@lru_cache(None)
def extended_charges():
    return {a: 3*len(word)-sum(a) for a, word in extended_words().items()}


def segment(counts, width, return_parts=False):
    """Find a least-charge partition for the ordered list of predecessors."""
    costs = extended_charges() if width == 8 else local_charges()
    dist = [0]
    starts = []
    for j in range(1, len(counts) + 1):
        value, first = min((dist[i] + costs[counts[i:j]], i)
                           for i in range(max(0, j-width), j) if counts[i:j] in costs)
        dist.append(value)
        starts.append(first)
    if not return_parts:
        return dist[-1]
    parts = []
    j = len(counts)
    while j:
        i = starts[j-1]
        parts.append((i, counts[i:j]))
        j = i
    return dist[-1], parts


def layouts(active, r):
    """Yield initial gather, packet start, and the remaining code in order."""
    n = len(active)
    for start, bit in enumerate(active):
        if bit:
            continue
        row = active[start:] + active[:start]
        if r == 1:
            yield 0, start, tuple(map(int, row[1:]))
        else:
            g = row.index(False, 1) - 1
            # Move the terminating zero to just after the starting zero.
            yield g, start, (1,)*g + tuple(2*b for b in row[g+2:])


def has_packet(active):
    extended = tuple(active) * 2
    return any(not any(extended[i:i+3]) for i in range(len(active)))


@lru_cache(None)
def small_prefixes():
    return json.loads(Path(__file__).with_name("binary_residual_prefixes.json").read_text())


def binary_word(active, height):
    n = len(active)
    if n < 8 or active.count(False) < 3 or height <= 0:
        raise ValueError("Need at least eight sites, three zeros and positive height.")
    active = tuple(map(bool, active))
    if n <= 34:
        bits = "".join("1" if bit else "0" for bit in active)
        canonical, start = min((bits[i:]+bits[:i], i) for i in range(n))
        prefix = small_prefixes().get(f"{height}/{canonical}")
        if prefix is not None:
            word = list(shifted(prefix, start, n))
            source = binary_source(active, height)
            return word + perfect_finish(outgoing_counts(apply_affine(source, word)))
    r = height % 3
    clipped = height - r
    word = compatible_word([clipped*b for b in active])[0] if clipped else []
    if not r:
        return word
    active = tuple(active[(i-clipped) % n] for i in range(n))
    width = 8 if n >= 10 and r == 2 else 8-r
    table = extended_words() if width == 8 else local_words()
    _, g, start, c = min(((0, 14, 10)[g % 3] + segment(c, width), g, start, c)
                         for g, start, c in layouts(active, r))
    if g:
        word.extend(insert_left(start + 1, g, n))
    for i, part in segment(c, width, return_parts=True)[1]:
        word.extend(shifted(table[part], start + r + i, n))
    return word


@lru_cache(None)
def slab(r, width):
    by_count = [0] * (width + 1)
    for a in product((0, r), repeat=width):
        p = a.count(r)
        by_count[p] = max(by_count[p], segment(a, 8-r))
    return tuple(by_count)


@lru_cache(None)
def blocks(r, length, width):
    if length <= width:
        return slab(r, length)
    left = blocks(r, length-width, width)
    right = slab(r, width)
    return tuple(max(left[j-i]+right[i] for i in
                     range(max(0, j-len(left)+1), min(width, j)+1))
                 for j in range(length+1))


def rounded(charge, length):
    # Each four-cycle is odd, and charge = 3N-length = 2*length mod 6.
    return charge - (charge-2*length) % 6


def parameter_bound(n, p, height, min_gap):
    """Bounds when the shortest zero-to-zero positive run has given length."""
    r = height % 3
    init = 6 if height > r else 0
    if p == 1:
        return 14
    if r == 1:
        return init + min(14*p, *(blocks(1, n-1, w)[p] for w in (7, 10, 12, 14)))
    g = min_gap
    pair = (0, 14, 10)[g % 3]
    finish = min(10*p+4*g, 22*((n+9)//12)+6*g)
    if g == 0:
        finish = min(finish, *(blocks(2, n-2, w)[p] for w in (6, 10, 12, 14, 15, 16)))
    return init + pair + finish


def gap_words(p, z, g):
    """All cyclic layouts with a distinguished first zero and minimum gap g.

    A shortest gap can be fixed immediately after that zero by rotation.
    """
    extra = p-z*g
    for bars in combinations(range(extra+z-2), z-2):
        cuts = (-1,) + bars + (extra+z-2,)
        gaps = [g] + [g+b-a-1 for a, b in zip(cuts, cuts[1:])]
        yield tuple(bit for run in gaps for bit in ((False,) + (True,)*run))


def longest_words(n, p, longest, omit_triples):
    """All layouts cut just before a longest run of positives."""
    def extend(bits, ones, zeros, last_ones, last_zeros):
        if not (ones or zeros):
            if not omit_triples or last_zeros <= 1:  # Include the first zero.
                yield bits
            return
        if ones and last_ones < longest:
            yield from extend(bits+(1,), ones-1, zeros, last_ones+1, 0)
        if zeros and (not omit_triples or last_zeros < 2):
            yield from extend(bits+(0,), ones, zeros-1, 0, last_zeros+1)
    yield from extend((0,) + (1,)*longest + (0,), p-longest, n-p-2, 0, 1)


@lru_cache(None)
def advance(state, symbol, width):
    """Append a count to an optimal partition, retaining normalized distances."""
    tail, values = state
    new_tail = tail + (symbol,)
    costs = extended_charges() if width == 8 else local_charges()
    step = min(values[-j] + costs[new_tail[-j:]]
               for j in range(1, min(width, len(new_tail))+1) if new_tail[-j:] in costs)
    recent = tuple(v-step for v in values[-(width-1):]) + (0,)
    return (new_tail[-(width-1):], recent), step


@lru_cache(None)
def machine(width, alphabet):
    empty = ((), (0,))
    queue = deque([empty])
    ids = {empty: 0}
    edges = []
    while queue:
        current = queue.popleft()
        row = []
        for b in alphabet:
            state, step = advance(current, b, width)
            if state not in ids:
                ids[state] = len(ids)
                queue.append(state)
            row.append((ids[state], step))
        edges.append(row)
    return ids, edges


def check_potential(r, scale, positive, zero, expected, width=None, isolated=False):
    """Check a potential for the two transitions out of every reachable state."""
    ids, raw = machine(8-r if width is None else width, (0, r))
    edges = [[] for _ in raw]
    for (tail, _), i in ids.items():
        for bit, ((j, step), fee) in enumerate(zip(raw[i], (zero, positive))):
            if not (isolated and bit == 0 and tail and tail[-1] == 0):
                edges[i].append((j, scale*step - fee))
    h = [None] * len(edges)
    h[0] = 0
    for _ in range(len(edges)):
        changed = False
        for i, row in enumerate(edges):
            if h[i] is None:
                continue
            for j, reward in row:
                proposed = h[i] + reward
                if h[j] is None or proposed > h[j]:
                    h[j] = proposed
                    changed = True
        if not changed:
            break
    reached = [v for v in h if v is not None]
    assert h[0] == 0 and max(reached) == expected
    assert all(h[j] >= h[i] + reward for i, row in enumerate(edges)
               if h[i] is not None for j, reward in row)
    return len(reached)


def run_bounds(r, gap, lengths, width=None, max_zero=False):
    """Worst exact partition cost by length and population under a run bound.

    In residue one the anchor is followed by a longest positive run and a
    zero. In residue two the gather starts at a shortest positive run.
    """
    width = width or 8-r
    if max_zero:
        prefix = (0,)*(gap-2) + (2,)
    else:
        prefix = (1,)*gap + ((0,) if r == 1 else ())
    state, initial = ((), (0,)), 0
    for b in prefix:
        state, step = advance(state, b, width)
        initial += step
    # The suffix uses only 0 and r, even after a mixed gather prefix.
    ids = {state: 0}
    queue = deque([state])
    edges = []
    while queue:
        state = queue.popleft()
        row = []
        for b in (0,r):
            child, step = advance(state,b,width)
            if child not in ids:
                ids[child] = len(ids)
                queue.append(child)
            row.append((ids[child],step))
        edges.append(row)
    states = {(0, 0, 0): initial}
    result = {}
    last_length = max(lengths)
    for length in range(last_length+1):
        if length in lengths:
            worst = [-1] * (length+1)
            for (_, p, run), cost in states.items():
                if r == 1 or run == (0 if max_zero else gap):
                    worst[p] = max(worst[p], cost)
            result[length] = worst
        if length == last_length:
            break
        after = {}
        for (i, p, run), cost in states.items():
            if r == 1 or (run < gap if max_zero else run == gap):
                j, step = edges[i][0]
                key = (j, p, run+1 if max_zero else 0)
                after[key] = max(after.get(key, -1), cost+step)
            if r == 2 or run < gap:
                j, step = edges[i][-1]
                key = (j, p+1, 0 if max_zero else min(gap, run+1))
                after[key] = max(after.get(key, -1), cost+step)
        states = after
    return result


def verify_two_spares():
    """The outstanding height-two residue with z exactly M+2."""
    assert check_potential(2,10,3,15,97,width=8) == 744
    restricted = check_potential(2,1,1,0,9,width=8,isolated=True)
    jobs = []
    requests = {}
    for n in (9, *range(11,136)):
        for z in range(4,n):
            h = z-2
            if h % 3 != 2:
                continue
            p = n-z
            room = 3*((n*n//4+4)//3) - p*h
            for g in range(p//z+1):
                init = 6 if h > 2 else 0
                pure = (3*(p-g)+15*(z-2)+97)//10
                if g:
                    pure = min(pure,p-g+9)
                coarse = init+2*(0,14,10)[g%3]+pure
                if n >= 10 and rounded(coarse,p*h) <= room:
                    continue
                if n == 9:
                    jobs.append((n,p,g,-1,0,0))
                    continue
                anchors = (0,) if g else range(max(2,(z+p-1)//p),z+1)
                for longest in anchors:
                    length = n-2-g if g else n-longest-1
                    count = p-g if g else p-1
                    requests.setdefault((g,longest),set()).add(length)
                    jobs.append((n,p,g,longest,length,count))
    bounds = {(g,longest): run_bounds(2,g or longest,lengths,width=8,
                                       max_zero=bool(longest))
              for (g,longest),lengths in requests.items()}
    checks = fallback = 0
    for n,p,g,longest,length,count in jobs:
        z = n-p
        h = z-2
        cap = (n*n//4+4)//3
        room = 3*cap-p*h
        if longest >= 0:
            value = bounds[g,longest][length][count]
            init = 6 if h > 2 and longest < 3 else 0
            if value < 0 or init+(0,14,10)[g%3]+value <= room:
                continue
        cases = gap_words(p,z,g) if longest <= 0 else (
            tuple(1-b for b in a) for a in longest_words(n,z,longest,False))
        seen = set()
        for a in cases:
            key = min(a[i:]+a[:i] for i in range(n))
            if key in seen:
                continue
            seen.add(key)
            checks += 1
            init = 6 if h > 2 and not has_packet(a) else 0
            width = 8 if n >= 10 else 6
            if all(init+(0,14,10)[j%3]+segment(c,width) > room
                   for j,_,c in layouts(a,2)):
                fallback += 1
                word = binary_word(a,h)
                assert len(word) <= cap
                assert apply_affine(binary_source(a,h),word) == list(range(n))
    print(f"Two spare zeros: {restricted} restricted states, {checks} layouts, "
          f"{fallback} full replays")


def verify_small():
    local = local_charges()
    assert max(local[a] for a in local if len(a) <= 6) == 14
    assert max(local[a] for a in local if a and max(a) <= 1) == 14
    assert max(slab(2, 12)) == 22
    assert check_potential(1, 10, 14, 21, 126) == 837
    assert check_potential(2, 1, 0, 2, 10) == 184
    requests = {}
    pending = []
    params = 0
    for n in (9, *range(11, 90)):
        cap = (n*n//4 + 4)//3
        for p in range(1, n):
            z = n-p
            for height in range(1, z-2):
                r = height % 3
                if r == 0 or z-height < 5-r:
                    continue
                length = p*height
                room = 3*cap-length
                for g in (range(p//z+1) if r == 2 else (0,)):
                    params += 1
                    if rounded(parameter_bound(n,p,height,g), length) <= room:
                        continue
                    gaps = range((p+z-1)//z,p+1) if r == 1 else (g,)
                    for anchor in gaps:
                        tail = n-2-anchor
                        if tail >= 0:
                            requests.setdefault((r,anchor), set()).add(tail)
                            pending.append((n,p,height,anchor))
    bounds = {key: run_bounds(*key, lengths) for key, lengths in requests.items()}
    checks = fallback = 0
    for n, p, height, g in pending:
        r = height % 3
        cap = (n*n//4+4)//3
        room = 3*cap-p*height
        init = 6 if height > r else 0
        cost = bounds[r,g][n-2-g][p-g]
        if cost < 0:
            continue
        worst = cost + init + ((0,14,10)[g%3] if r == 2 else 0)
        if worst <= room:
            continue
        omit_triples = init > 0 and worst-init <= room
        cases = longest_words(n,p,g,omit_triples) if r == 1 else gap_words(p,n-p,g)
        seen = set()
        for a in cases:
            packet = has_packet(a)
            if packet and omit_triples:
                continue
            key = min(a[i:]+a[:i] for i in range(n))
            if key in seen:
                continue
            seen.add(key)
            checks += 1
            start_cost = 0 if packet else init
            if all(start_cost+(0,14,10)[j%3]+segment(c,8-r) > room
                   for j, _, c in layouts(a,r)):
                fallback += 1
                word = binary_word(a,height)
                assert len(word) <= cap
                assert apply_affine(binary_source(a,height),word) == list(range(n))
    for key, prefix in small_prefixes().items():
        height, bits = key.split("/")
        n = len(bits)
        source = binary_source([b == "1" for b in bits],int(height))
        after = apply_affine(source,prefix)
        tail = perfect_finish(outgoing_counts(after))
        assert apply_affine(after,tail) == list(range(n))
        assert len(prefix)+len(tail) <= (n*n//4+4)//3
    print(f"{params:,} finite parameter cases and {checks:,} explicit cyclic layouts")
    print(f"{fallback:,} full word replays, {len(small_prefixes())} stored prefixes")


if __name__ == "__main__":
    verify_small()
    verify_two_spares()
    rng = random.Random(764097)
    for _ in range(220):
        n = rng.randrange(9, 92)
        z = rng.randrange(6, n)
        zero = set(rng.sample(range(n), z))
        a = [i not in zero for i in range(n)]
        h = rng.choice([h for h in range(1,z) if h%3 == 0 or z-h >= (4 if h%3==1 else 2)])
        w = binary_word(a, h)
        assert apply_affine(binary_source(a,h), w) == list(range(n))
        assert len(w) <= (n*n//4+4)//3
    print("220 complete physical words also sort their specified affine lifts.")
