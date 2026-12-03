"""Certify one physical turn into the six-surplus family from a prescribed histogram."""
from collections import Counter
from functools import lru_cache
from pathlib import Path

from verify_twentyone_surplus_histograms import layer, minimum_surplus, orbit

HERE = Path(__file__).resolve().parent
N = 21


def read_rows():
    rows = []
    seen = set()
    for line in (HERE / 'twentyone_surplus_neighbor_histograms.tsv').read_text().splitlines():
        t, *values = map(int, line.split())
        h = tuple(values[:N])
        marker, depth, visits = values[N:]
        assert min(h) >= 0 and sum(h) == N and max(h) < 12 and sum(x > 0 for x in h) > 4
        assert h[marker] > 0 and 4 <= depth <= N and visits > 0
        assert min(orbit(h)) == h and h not in seen and minimum_surplus(h) == t
        seen.add(h)
        rows.append((t, h, marker, depth, visits))
    return rows


def every_context(h, marker, stop, previous):
    # Translate the source of one copy of 'marker' to zero. This preserves all displacements.
    remaining = list(h)
    remaining[marker] -= 1
    used = {marker}
    assigned = {0: marker}
    order = [x % N for k in range(1, 11) for x in (-k, k)]
    visits = 0

    @lru_cache(None)
    def turn_hits(word):
        for move in (-1, 1):
            after = list(h)
            for j, a in enumerate(word):
                shift = (-3 if j == 0 else 1) if move == 1 else (3 if j == 3 else -1)
                after[a] -= 1
                after[(a+shift) % N] += 1
            if tuple(after) in previous:
                return True
        return False

    def grow():
        nonlocal visits
        visits += 1
        assert len(assigned) < stop, (h, sorted(assigned.items()))
        i = order[len(assigned)-1]
        for a, copies in enumerate(remaining):
            target = (i+a) % N
            if not copies or target in used:
                continue
            assigned[i] = a
            remaining[a] -= 1
            used.add(target)
            for offset in range(4):
                sites = tuple((i-offset+j) % N for j in range(4))
                if all(s in assigned for s in sites) and turn_hits(tuple(assigned[s] for s in sites)):
                    break
            else:
                grow()
            used.remove(target)
            remaining[a] += 1
            del assigned[i]
    grow()
    return visits


def signed_board(h, board):
    assert sorted(board) == list(range(N))
    displacement = [(x-i) % N for i,x in enumerate(board)]
    assert tuple(displacement.count(j) for j in range(N)) == h
    sign = sum(a > b for i,a in enumerate(board) for b in board[i+1:]) % 2
    return sign, all(displacement[i] != displacement[(i+1)%N] or
                     displacement[i] != displacement[(i+2)%N] for i in range(N))


def run():
    previous = set()
    for t in range(7):
        for h in layer(N,t):
            previous.update(orbit(h))
    assert len(previous) == 520233
    rows = read_rows()
    tally = Counter()
    for t,h,marker,depth,visits in rows:
        assert h not in previous and every_context(h,marker,depth,previous) == visits
        for name,value in [('orbits',1),('absolute',len(orbit(h))),('prefixes',visits)]:
            tally[t,name] += value
    counts = tuple(tuple(tally[t,x] for x in ('orbits','absolute','prefixes')) for t in (7,8,9))
    assert counts == ((48,2016,83949),(17,714,31591),(17,651,36961))
    print('Certified histogram orbits, absolute histograms and injective prefixes',counts)
    examples = {}
    for line in (HERE/'twentyone_surplus_neighbor_examples.tsv').read_text().splitlines():
        i,*p = map(int,line.split())
        assert i not in examples
        sign,sparse = signed_board(rows[i][1],p)
        assert sign == 0
        # Exercise the actual site moves at each absolute displacement phase.
        for d in range(N):
            board = [(x+d)%N for x in p]
            def hits(j, direction):
                sites = [(j+k)%N for k in range(4)]
                v = board.copy()
                for k,x in enumerate(sites):
                    v[x] = board[sites[(k+direction)%4]]
                hist = Counter((x-i)%N for i,x in enumerate(v))
                return tuple(hist[z] for z in range(N)) in previous
            assert any(hits(j,sign) for j in range(N) for sign in (-1,1))
        examples[i] = sparse
    assert len(examples)==77
    print('Distinct even examples',len(examples),'including',sum(examples.values()),'with no straight triple.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    run()
