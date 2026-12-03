"""Check the exact maximum circular adjacent-swap distance at each run count."""

from collections import deque
from math import factorial

from verify_six_long_runs import layout
from wrapped4_general import minimum_lift, outgoing_counts


def runs(board):
    n = len(board)
    return sum(board[(i+1)%n] != (v+1)%n for i,v in enumerate(board))


def witness(n, r):
    pairs = (r+3)//4
    moved = 2*pairs
    fixed = r-moved
    order = tuple(i^1 for i in range(moved))
    seams = (*range(1,fixed),moved)
    gaps = (1,)*(fixed-1) + (n-r+1,)
    board, b, _ = layout(order,seams,gaps,n//2-pairs)
    assert b == n//2 and runs(board) == r
    return tuple(board)


def balls(n):
    identity = tuple(range(n))
    distances = {identity: 0}
    queue = deque([identity])
    maximum = {}
    while queue:
        p = queue.popleft()
        lengths = distances[p]
        maximum[runs(p)] = lengths
        for i in range(n):
            j = (i+1)%n
            new = list(p)
            new[i],new[j] = new[j],new[i]
            key = tuple(new)
            if key not in distances:
                distances[key] = lengths+1
                queue.append(key)
    assert len(distances) == factorial(n)
    assert maximum == {0:n*n//4, **{r:n*n//4-(r+3)//4 for r in range(3,n+1)}}
    assert all(distances[witness(n,r)] == maximum[r] for r in range(3,n+1))


def check():
    for n in range(3,10):
        balls(n)
    count = 0
    for n in range(3,102):
        for r in range(3,n+1):
            board = witness(n,r)
            assert sum(outgoing_counts(minimum_lift(board))) == n*n//4-(r+3)//4
            count += 1
    print('Complete adjacent-swap graphs through nine sites, permutations',
          sum(factorial(n) for n in range(3,10)),
          'explicit extremizers through 101 sites',count,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    check()
