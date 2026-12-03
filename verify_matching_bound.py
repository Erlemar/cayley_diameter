"""Verify finite words and the induction for rotations of disjoint neighboring swaps.

Run with Python 3 and assertions enabled. The matching is encoded by its
ordered components: 1 for a singleton, 2 for an interchanged pair. The
certificate file records this string, the rotation offset, the number of
front letters, and signed one-based four-window starts. A split of -1
denotes a physical word on the circle.
"""

from functools import cache
from itertools import accumulate, product
from pathlib import Path
import gzip

from wrapped4_general import shifted, undo
from wrapped4_growth import all_cut_bounds, envelope, step
from verify_triple_tiles import turn


DATA = Path(__file__).with_name("matching_words.txt.gz")


def shapes(n):
    if n == 0:
        yield ()
        return
    for component in (1, 2):
        if component <= n:
            for tail in shapes(n-component):
                yield (component,) + tail


def labels(shape):
    start = 0
    result = []
    for width in shape:
        result.extend(reversed(range(start, start+width)))
        start += width
    return result


def linear_guards(shape, offset, front, back):
    n = sum(shape)
    inverse_back = undo(back)
    for cut in accumulate(shape, initial=0):
        def limits(word):
            left = right = cut
            for move in word:
                left = step(n, left, -1, move)
                right = step(n, right, 1, move)
            return left, right
        a, b = limits(front)
        c, d = limits(inverse_back)
        if b <= offset+c and a >= offset-n+d:
            yield cut


def physical_factors(shape, offset, word):
    # Conjugating a reversed sorting word by -offset realizes the
    # complementary offset because every matching is its own inverse.
    n = sum(shape)
    inverse = list(shifted(undo(word), -offset, n))
    for b, path in ((offset, word), (n-offset, inverse)):
        mirror = [-(1 if m > 0 else -1)*(1+(n-(abs(m)-1)-4) % n) for m in path]
        for s, e, w in ((shape, b, path), (shape[::-1], n-b, mirror)):
            bounds = all_cut_bounds(envelope(n, w))
            for i, d in enumerate(accumulate(s, initial=0)):
                if i == len(s):
                    break
                left, right = bounds[d]
                if right <= d+e and left >= d+e-n:
                    yield (s[i:] + s[:i], e)


def read_certificates():
    ordinary = {}
    factors = {}
    guards = {((1, 1, 1), d) for d in range(4)}
    count = 0
    direct = {}
    def save(table, key, length):
        table[key] = min(length, table.get(key, length))
    for n in range(1, 5):
        for shape in shapes(n):
            for b in range(n+1):
                state = labels(shape)
                state = state[b:] + state[:b]
                for t in range(4 if n == 4 else 1):
                    if state == list(range(n)):
                        # With four sites the shorter orientation gives
                        # a word on this sole nonwrapping window.
                        save(ordinary, (shape, b), min(t, 4-t))
                        save(factors, (shape, b), min(t, 4-t))
                    state = state[1:] + state[:1]
    with gzip.open(DATA, "rt", encoding="ascii") as stream:
        for row in stream:
            spelling, *numbers = row.split()
            shape = tuple(map(int, spelling))
            assert shape and set(shape) <= {1, 2}
            b, split, *word = map(int, numbers)
            n, parity = sum(shape), shape.count(2) % 2
            state = labels(shape)
            assert 0 <= b <= n
            if split >= 0:
                assert split <= len(word)
                front, back = word[:split], word[split:]
                for m in front:
                    turn(state, m)
                state = state[b:] + state[:b]
                for m in back:
                    turn(state, m)
                assert state == list(range(n))
                for s in (shape, shape[::-1]):
                    for j in (b, n-b):
                        save(ordinary, (s,j), len(word))
                        save(factors, (s,j), len(word))
                if n % 3 == b % 3 == 0 and abs(n-2*b) <= 3:
                    if 3*(len(word)-parity) <= b*(n-b):
                        for d in linear_guards(shape, b, front, back):
                            guards.add((shape, d))
                            guards.add((shape[::-1], n-d))
                physical = front + list(shifted(back, b, n))
            else:
                assert split == -1
                physical = word
                state = [(v+b) % n for v in state]
                for m in physical:
                    turn(state, m, cyclic=True)
                assert state == list(range(n))
                for j in (b,n-b):
                    save(direct, (necklace(shape),j), len(word))
            for key in physical_factors(shape, b, physical):
                save(factors, key, len(word))
            count += 1
    return count, ordinary, factors, guards, direct


def close_guards(guards):
    for n in range(6, 19, 3):
        for s in shapes(n):
            cuts = tuple(accumulate(s, initial=0))
            parity = s.count(2) % 2
            for j, d in enumerate(cuts[1:-1], 1):
                if d % 3:
                    continue
                a, b = s[:j], s[j:]
                if (a, 0) not in guards or (b, 0) not in guards:
                    continue
                if not parity and a.count(2) % 2:
                    continue
                for f in cuts:
                    if (a, f) in guards or (b, f-d) in guards:
                        guards.add((s, f))
            for i, x in enumerate(cuts[:-1]):
                for j in range(i+1, len(cuts)):
                    y = cuts[j]
                    if (y-x) % 3 or y-x == n:
                        continue
                    outer, inner = s[:i]+s[j:], s[i:j]
                    if (outer, x) not in guards or (inner, 0) not in guards:
                        continue
                    if not parity and inner.count(2) % 2:
                        continue
                    guards.update(((s, 0), (s, n)))
                    for f in cuts[i:j+1]:
                        if (inner, f-x) in guards:
                            guards.add((s, f))
    return guards


def split_guards(guards):
    # Index the two pieces of an exterior shape by their component strings.
    halves = {}
    for shape, d in guards:
        cuts = tuple(accumulate(shape, initial=0))
        split = cuts.index(d)
        halves.setdefault(shape[:split], set()).add(shape[split:])
    return halves


def centered_check(guards):
    close_guards(guards)
    for n in (12, 15, 18):
        assert all((s, 0) in guards for s in shapes(n))
    halves = split_guards(guards)

    def terminal(s):
        if (s, 0) in guards:
            return True
        n = sum(s)
        for i in range(len(s)+1):
            a = s[:i]
            if a not in halves:
                continue
            for j in range(i+1, len(s)+1):
                b = s[j:]
                if b not in halves[a]:
                    continue
                inner = s[i:j]
                size = sum(inner)
                if size >= n or (size < 12 and (inner, 0) not in guards):
                    continue
                if s.count(2) % 2 or inner.count(2) % 2 == 0:
                    return True
        return False

    for n in (21, 24, 27):
        assert all(terminal(s) for s in shapes(n) if s <= s[::-1])

    contexts = list(product((1,2), repeat=9))
    prefixes = {}
    for index, s in enumerate(contexts):
        for j in range(10):
            key = s[:j]
            prefixes[key] = prefixes.get(key, 0) | (1 << index)
    partners = {}
    for (s,d) in guards:
        if sum(s) > 18 or s.count(2) % 2:
            continue
        cut = tuple(accumulate(s, initial=0)).index(d)
        a, b = s[:cut], s[cut:][::-1]
        if b in prefixes:
            partners[a] = partners.get(a, 0) | prefixes[b]
    for s in contexts:
        ok = 0
        for j in range(10):
            ok |= partners.get(s[:j], 0)
        assert ok.bit_count() == len(contexts)
    print("All centered bases through 27 sites and all 262,144 pairs of end contexts verified.")


def eligible_factors(n, imbalance, parity, table, max_sites):
    b = (n-imbalance)//2
    slack = 3*((n*n//4+4)//3)-b*(n-b)
    accepted = set()
    for (s, j), cost in table.items():
        size = sum(s)
        if size > max_sites:
            continue
        m, t = n-size, b-j
        if m % 3 or t % 3 or abs(m-2*t) > 3:
            continue
        other_sign = parity ^ (s.count(2) % 2)
        if 3*(cost+other_sign)-j*(size-j) <= slack:
            accepted.add(s)
    return accepted


def avoidance_graph(factors):
    """States are the longest suffix that is a proper prefix of a forbidden factor."""
    minimal = []
    for word in sorted(factors, key=len):
        if not any(word[i:j] in factors for i in range(len(word))
                   for j in range(i+1, len(word)+1) if j-i < len(word)):
            minimal.append(word)
    prefixes = {()}
    for w in minimal:
        prefixes.update(w[:i] for i in range(1,len(w)))
    forbidden = set(minimal)
    nodes = sorted(prefixes)
    index = {w:i for i,w in enumerate(nodes)}
    edges = [[] for _ in nodes]
    for i, word in enumerate(nodes):
        for a in (1,2):
            target = word + (a,)
            if any(target[j:] in forbidden for j in range(len(target))):
                continue
            while target not in index:
                target = target[1:]
            edges[i].append((index[target],a))
    return edges


def avoiding_components(edges, residue, parity):
    """Strong components that admit a nonempty closed walk of the required weight."""
    reverse = [[] for _ in edges]
    for i, row in enumerate(edges):
        for j, _ in row:
            reverse[j].append(i)
    visited, order = set(), []
    def finish(v):
        if v not in visited:
            visited.add(v)
            for w, _ in edges[v]:
                finish(w)
            order.append(v)
    for i in range(len(edges)):
        finish(i)
    visited.clear()
    for v in reversed(order):
        if v in visited:
            continue
        comp = {v}
        frontier = [v]
        visited.add(v)
        while frontier:
            for w in reverse[frontier.pop()]:
                if w not in visited:
                    visited.add(w)
                    frontier.append(w)
                    comp.add(w)
        source = (v,0,0)
        seen, frontier = {source}, [source]
        permitted = False
        while frontier:
            i, mod, sign = frontier.pop()
            for j, a in edges[i]:
                if j not in comp:
                    continue
                state = (j, (mod+a) % 6, sign ^ (a==2))
                if state == (v,residue,parity):
                    permitted = True
                if state not in seen:
                    seen.add(state)
                    frontier.append(state)
        if permitted:
            yield comp


def necklace(s):
    return min(t[j:]+t[:j] for t in (s,s[::-1]) for j in range(len(s)))


def finite_avoiders(n, parity, edges, components):
    """Enumerate cyclic words of exactly n sites in the indicated components."""
    answers = set()
    for comp in components:
        for root in comp:
            @cache
            def possible(i, length, sign):
                if length == 0:
                    return i == root and sign == 0
                return any(j in comp and a <= length and possible(j,length-a,sign ^ (a==2))
                           for j,a in edges[i])
            def walk(i, length, sign, path):
                if length == 0:
                    # This early test avoids rotating a word at every cyclic start.
                    if path[0] == min(path) and all(path <= path[k:]+path[:k] for k in range(1,len(path))):
                        answers.add(necklace(path))
                    return
                for j,a in edges[i]:
                    if j in comp and a <= length and possible(j,length-a,sign ^ (a==2)):
                        walk(j,length-a,sign ^ (a==2),path+(a,))
            if possible(root,n,parity):
                walk(root,n,parity,())
    return answers


def joined_small(s, b, ordinary, factors):
    """Take any contiguous matching as a two-part child on a multiple of three sites."""
    n = sum(s)
    cap = (n*n//4+4)//3
    for i in range(len(s)):
        order = s[i:]+s[:i]
        if factors.get((order,b), cap+1) <= cap:
            return True
        for k in range(1,len(s)):
            outer, inner = order[:k], order[k:]
            m = sum(inner)
            if m % 3:
                continue
            size = n-m
            for e in range(0,m+1,3):
                j = b-e
                if not 0 <= j <= size:
                    continue
                local = ordinary.get((inner,e), cap+1)
                if m >= 12 and abs(m-2*e) <= 3:
                    local = min(local, e*(m-e)//3 + inner.count(2)%2)
                cost = factors.get((outer,j), cap+1)+local
                if 3*cost+(m-e)*j+e*(size-j) <= 3*cap:
                    return True
    return False


def separated_budget(n, imbalance, parity, ordinary):
    """Try a length that can always be cut out, with its complement centered."""
    from verify_local_interval import exchange
    b = (n-imbalance)//2
    slack = 3*((n*n//4+4)//3)-b*(n-b)
    for size in range(6, min(n,25)+1):
        m = n-size
        if m % 3 or (n % 2 == 0 and size % 2) or m == 3:
            continue
        for t in range(0,m+1,3):
            j = b-t
            if abs(m-2*t) > 3 or not 0 <= j <= size:
                continue
            loop = exchange(j, size-j)
            if loop == float("inf"):
                continue
            costs = []
            for p in (0,1):
                q = p ^ parity
                if m == 0:
                    if q:
                        continue
                    extra = 0
                elif m <= 9:
                    extra = max(ordinary[s,t] - t*(m-t)//3 for s in shapes(m) if s.count(2)%2 == q)
                else:
                    extra = q
                line = (5*size+3)//6
                line -= (line-p) % 2
                costs.append(3*(line+loop+extra)-j*(size-j))
            if max(costs) <= slack:
                return size, j
    return None


def replay_insertions():
    from random import Random
    from wrapped4_intervals import insert_physical
    rng = Random(519683)
    children, roots = [], []
    with gzip.open(DATA, "rt", encoding="ascii") as stream:
        for row in stream:
            spelling, *fields = row.split()
            shape = tuple(map(int, spelling))
            n = sum(shape)
            b, split, *word = map(int, fields)
            if n in (6,9,12) and b % 3 == 0 and split >= 0:
                children.append((labels(shape), b, word[:split], word[split:]))
            if split == -1:
                roots.append((shape, b, word))
    assert roots and children
    count = 0
    for shape, b, word in roots:
        n = sum(shape)
        bounds = all_cut_bounds(envelope(n,word))
        cuts = [d for d,(lo,hi) in enumerate(bounds) if lo >= d+b-n and hi <= d+b]
        for d in cuts[:2]:
            child = rng.choice(children)
            source, path = insert_physical(labels(shape), b, word, d, child)
            original = source.copy()
            for move in path:
                turn(source, move, cyclic=True)
            assert source == list(range(len(source)))
            enlarged = [v+(len(child[0]) if v >= d else 0) for v in labels(shape)]
            enlarged[d:d] = [d+v for v in child[0]]
            assert original == [(v+b+child[1]) % len(source) for v in enlarged]
            count += 1
    assert count >= 80
    print(f"{count} physical insertions with independently replayed endpoints.")


def all_offsets(ordinary, factors, direct):
    from verify_local_interval import exchange
    for n in range(6,13):
        assert max(ordinary[s,0] for s in shapes(n)) <= (5*n+3)//6
    for v in range(8,14):
        assert 3*exchange(1,v)-v <= 10 and 3*exchange(2,v)-2*v <= 4
    for q in (0,1):
        assert max(ordinary[s,3] for s in shapes(6) if s.count(2)%2 == q) <= 5-q

    classes = short_checks = avoiders = max_factor = 0
    def finite(n,d,p,allowed):
        nonlocal short_checks, avoiders
        graph = avoidance_graph(allowed)
        survivors = finite_avoiders(n,p,graph,avoiding_components(graph,n%6,p))
        for s in survivors:
            b = (n-d)//2
            assert direct.get((s,b), n*n) <= (n*n//4+4)//3 or joined_small(s,b,ordinary,factors), (n,b,s)
        short_checks += 1
        avoiders += len(survivors)

    for d in range(13):
        for r in range(d%2,6,2):
            for p in (0,1):
                if (d,r) == (0,0):
                    continue
                n0 = 60+r
                allowed = eligible_factors(n0,d,p,factors,20)
                for h in sorted({sum(s) for s in allowed}):
                    short = {s for s in allowed if sum(s) <= h}
                    graph = avoidance_graph(short)
                    if not list(avoiding_components(graph,r,p)):
                        break
                else:
                    raise AssertionError((r,d,p))
                classes += 1
                max_factor = max(max_factor,h)
                for n in range(19,h+12):
                    if n%6 == r:
                        finite(n,d,p,{s for s in short if sum(s)<=n-12})
    for d in (13,14,15):
        for r in range(d%2,6,2):
            for p in (0,1):
                # At n0 the companion has >=12 sites. Adding six preserves
                # the local offset and the same central rounding.
                assert separated_budget(60+r,d,p,ordinary) is not None
                for n in range(19,60):
                    if n%6 == r and separated_budget(n,d,p,ordinary) is None:
                        finite(n,d,p,eligible_factors(n,d,p,factors,n-12))
    print(f"{classes} residue and sign cases covered by factors of at most {max_factor} sites.")
    print(f"{short_checks} smaller cases checked, including {avoiders:,} surviving matching necklaces.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that every assertion is checked.")
    count, ordinary, factors, guards, direct = read_certificates()
    print(f"{count:,} literal sorting words replayed.", flush=True)
    centered_check(guards)
    all_offsets(ordinary, factors, direct)
    replay_insertions()
