"""Exact adjacent-swap budget with a prescribed rotation between two linear words."""

from collections import Counter
from itertools import permutations


def inversion_count(values):
    return sum(x>y for i,x in enumerate(values) for y in values[i+1:])


def adjacent_certificate(sigma,b):
    n = len(sigma)
    displacement = [v-i for i,v in enumerate(sigma)]
    selected = set(sorted(range(n),key=displacement.__getitem__,reverse=True)[:b])
    order = list(range(n))
    first = []
    for j,i in enumerate(sorted(selected)):
        k = order.index(i)
        while k>j:
            order[k-1],order[k] = order[k],order[k-1]
            first.append(k)
            k -= 1
    values = [sigma[i] for i in order[b:]+order[:b]]
    second = []
    for i in range(1,n):
        j = i
        while j and values[j] < values[j-1]:
            values[j-1],values[j] = values[j],values[j-1]
            second.append(j)
            j -= 1
    length = b*(n-b)+inversion_count(sigma)-2*sum(displacement[i] for i in selected)
    assert len(first)+len(second) == length and values == list(range(n))
    return first,second


def all_distances(n,b,width):
    """Two-sided BFS with linear generators of the given window width."""
    start = bytes((i+b)%n for i in range(n))
    front = [start]
    dist = {start:0}
    generators = []
    for i in range(n-width+1):
        win = bytes(range(i,i+width))
        for sign in ((1,) if width == 2 else (1,-1)):
            generators.append((i,sign,bytes.maketrans(win,win[sign:]+win[:sign])))
    depth = 0
    while front:
        depth += 1
        following = []
        for state in front:
            for i,sign,mapping in generators:
                window = state[i:i+width]
                p = state[:i]+window[sign:]+window[:sign]+state[i+width:]
                q = state.translate(mapping)
                for child in (p,q):
                    if child not in dist:
                        dist[child] = depth
                        following.append(child)
        front = following
    return dist


def check_minimum_seam():
    from wrapped4_general import minimum_lift, outgoing_counts
    count = 0
    for n in range(3,8):
        for x in permutations(range(n)):
            lift = minimum_lift(x)
            d = sum(outgoing_counts(lift))
            b = max(v-i for i,v in enumerate(lift))
            sigma = tuple((v-b)%n for v in x)
            first, second = adjacent_certificate(sigma,b)
            assert len(first)+len(second) == d
            count += 1
    print(f"The maximum-displacement seam realizes the adjacent distance for {count:,} inputs.")


def check_changing_seam():
    """A physical four-turn word whose two-part length is six at every second seam."""
    x = (0,1,3,2,4,6,7,8,5)
    n = len(x)
    word = (9,-8,-5,3)
    current = list(x)
    for m in word:
        i = abs(m)-1
        old = current.copy()
        for j in range(4):
            current[(i+j)%n] = old[(i+(j+(1 if m>0 else -1))%4)%n]
    assert current == list(range(n))

    def ball(root, radius, two_sided):
        seen = {root:0}
        front = [root]
        for depth in range(1,radius+1):
            following = []
            for node in front:
                for i in range(n-3 if two_sided else n):
                    for step in (-1,1):
                        v = list(node)
                        for k in range(4):
                            v[(i+k)%n] = node[(i+(k+step)%4)%n]
                        candidates = [tuple(v)]
                        if two_sided:
                            candidates.append(tuple(i+(a-i+step)%4 if i<=a<i+4 else a for a in node))
                        for child in candidates:
                            if child not in seen:
                                seen[child] = depth
                                following.append(child)
            front = following
        return seen

    def meet(a,b):
        return min(cost+b[w] for w,cost in a.items() if w in b)
    assert meet(ball(x,2,False),ball(tuple(range(n)),2,False)) == 4
    for b in range(n):
        sigma = tuple((v-b)%n for v in x)
        inverse = tuple(sigma.index(i) for i in range(n))
        rotation = tuple((i+b)%n for i in range(n))
        assert meet(ball(inverse,3,True),ball(rotation,3,True)) == 6
    print("One four-turn physical word requires six turns at every second seam of the fixed chart.")


def check_chord_matchings():
    """Compare the chord-crossing formula with an independent circular adjacent BFS."""
    from collections import deque

    def matchings(sites):
        if not sites:
            yield ()
            return
        a, *tail = sites
        yield from matchings(tail)
        for i, b in enumerate(tail):
            for rest in matchings(tail[:i] + tail[i+1:]):
                yield ((a, b),) + rest

    equalities = inequalities = 0
    for n in range(3, 9):
        identity = tuple(range(n))
        queue = deque([identity])
        distances = {identity: 0}
        while queue:
            p = queue.popleft()
            for i in range(n):
                j = (i+1) % n
                q = list(p)
                q[i], q[j] = q[j], q[i]
                q = tuple(q)
                if q not in distances:
                    distances[q] = distances[p] + 1
                    queue.append(q)
        for chords in matchings(list(identity)):
            sigma = list(identity)
            for i, j in chords:
                sigma[i], sigma[j] = sigma[j], sigma[i]
            lengths = sorted(j-i for i, j in chords)
            k = len(chords)
            crossings = sum(i < h < j < l for i, j in chords for h, l in chords)
            assert inversion_count(sigma) == 2*sum(lengths) - k - 2*crossings
            for b in range(n):
                x = tuple((v+b) % n for v in sigma)
                omitted = max(0, k-min(b, n-b))
                upper = b*(n-b)-k-2*crossings+2*sum(lengths[:omitted])
                first, last = adjacent_certificate(sigma, b)
                assert len(first)+len(last) == upper
                if omitted:
                    inequalities += 1
                    assert distances[x] <= upper
                else:
                    equalities += 1
                    assert distances[x] == upper
    print(f"Rotated chord matchings agree at {equalities:,} exact offsets and {inequalities:,} further upper bounds.")


def verify():
    checked = 0
    for n in range(2,8):
        for b in range(n):
            dist = all_distances(n,b,2)
            maximum = b*(n-b)+abs(n-2*b)*(abs(n-2*b)-1)//2
            assert max(dist.values()) == maximum
            for p in permutations(range(n)):
                a,c = adjacent_certificate(p,b)
                inverse = bytes(p.index(i) for i in range(n))
                assert dist[inverse] == len(a)+len(c)
                if b in (n//2,(n+1)//2):
                    assert len(a)+len(c) <= n*n//4
                checked += 1
    print(f"{checked:,} adjacent two-part distances agree with independent BFS.",flush=True)
    for b in (4,3):
        dist = all_distances(9,b,4)
        hist = Counter(dist.values())
        assert len(dist) == 362880
        if b == 4:
            assert max(hist) == 8 and hist[8] == 5211
        else:
            assert max(hist) == 9 and hist[9] == 8
        print(f"Nine sites, cut shift {b}: {dict(sorted(hist.items()))}.",flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
    check_minimum_seam()
    check_changing_seam()
