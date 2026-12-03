"""Check the relaxed cyclic bin metric by BFS on integer contingency tables."""
from collections import Counter, deque


def distances(capacities):
    """Rows give the present bins and columns the target bins."""
    m = len(capacities)
    width = max(capacities).bit_length()
    mask = (1 << width) - 1
    cell = [[1 << (width*(m*i+j)) for j in range(m)] for i in range(m)]
    target = sum(k*cell[i][i] for i, k in enumerate(capacities))
    neighbors = []
    for i in range(m):
        j = (i+1) % m
        for a in range(m):
            for b in range(m):
                if a != b:
                    neighbors.append((mask*cell[i][a], mask*cell[j][b],
                                      cell[i][b]+cell[j][a]-cell[i][a]-cell[j][b]))
    distance = {target: 0}
    queue = deque([target])
    while queue:
        state = queue.popleft()
        following = distance[state]+1
        for outgoing, incoming, delta in neighbors:
            if state & outgoing and state & incoming:
                successor = state+delta
                if successor not in distance:
                    distance[successor] = following
                    queue.append(successor)
    return distance, cell


def shifted(cell, shifts):
    m = len(cell)
    return sum(cell[i][(i+t) % m] for i in range(m) for t in shifts)


def verify():
    for sizes in [(3,)*m for m in (3, 4, 5)] + [(3, 3, 3, 4), (3, 3, 4, 4)]:
        m = len(sizes)
        h = min(sizes)
        t = m//2
        values, cell = distances(sizes)
        by_distance = Counter(values.values())
        diameter = max(by_distance)
        surplus = sum(sizes)-h*m
        assert diameter <= h*(m*m//4)+surplus*t
        if not surplus:
            peaks = {state for state, d in values.items() if d == diameter}
            assert peaks == {shifted(cell, [b]*h) for b in {t, m-t}}
            assert diameter == h*(m*m//4)
            if m % 2:
                for s in range(h+1):
                    state = shifted(cell, [t]*(h-s)+[t+1]*s)
                    assert values[state] == diameter-t*min(s, h-s)
        print(sizes, len(values), 'states, diameter', diameter,
              'attained by', by_distance[diameter])


if __name__ == '__main__':
    verify()
