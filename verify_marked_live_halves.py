"""Physical words and cut identities for the marked half-turn lemmas."""

from collections import deque
from itertools import combinations, permutations
from math import comb
from random import Random


def shift(word, start, n):
    return [((start + abs(g) - 1) % n + 1) * (1 if g > 0 else -1) for g in word]


def undo(word):
    return [-g for g in reversed(word)]


def replay(board, word):
    board = list(board)
    for g in word:
        sites = [(abs(g) - 1 + j) % len(board) for j in range(4)]
        values = [board[x] for x in sites]
        values = values[1:] + values[:1] if g > 0 else values[-1:] + values[:-1]
        for i, x in zip(sites, values):
            board[i] = x
    return board


def exchange(start, a, b, n):
    """Exchange ordered intervals with a three-divisible left width."""
    assert a % 3 == 0
    return [-((start + i + j) % n + 1)
            for i in reversed(range(0, a, 3)) for j in range(b)]


REV = {
    6: (-1, 3, -1, 3, -1),
    7: (-1, -2, 4, -2, 4, -2, 1),
    8: (-1, -2, -3, 4, -3, 2, -5, 4, -1, 2),
    9: (-1, -2, -3, 4, -5, 4, 1, -6, -3, 1, -4, 1),
    10: (-1, -2, -3, -4, -1, -5, 2, -1, 7, -5, 7, -5, 3, -1, -2),
    11: (-1, -2, -3, -4, -1, -5, -2, -6, -3, -7, 8, 5, -3, 1, 7, -6, 5, -2, 1),
}


def reverse_line(width, start, n):
    word = []
    while width >= 12:
        word.extend(shift(REV[6], start, n))
        word.extend(exchange(start, 6, width - 6, n))
        width -= 6
    word.extend(shift(REV[width], start, n))
    return word


RECT = {
    (1,1): (1,3,2,3,3), (2,1): (2,1,2,2), (2,2): (1,1),
    (4,1): (2,1,2,1), (4,2): (3,3,1,1), (4,4): (-2,5,3,3,1,-4),
    (5,1): (1,1,-3,2,1), (5,2): (-3,-4,1,1),
    (5,4): (-3,-4,5,6,5,2,1,-4), (5,5): (-3,-4,1,1,-5,-6,-7,4,3),
}


def omega(a,b):
    if a*b % 3 == 0:
        return 0
    if a == b == 1:
        return 14
    return 2*(a*b%3) + 6*(min(a,b) == 1)


def rectangle(start, a, b, n):
    """Exchange two ordered runs. Short seeds restore borrowed positions."""
    if not a or not b:
        return []
    if a % 3 == 0:
        return exchange(start,a,b,n)
    if b % 3 == 0 or a < b:
        return undo(rectangle(start,b,a,n))
    if (a,b) in RECT:
        return shift(RECT[a,b],start,n)
    if a > 5:
        residual = 3 + a % 3
        return exchange(start+residual,a-residual,b,n) + rectangle(start,residual,b,n)
    raise ValueError((a,b))


def gather(sites, start, n):
    """Stably gather ordered marks into one interval on the periodic line."""
    word = []
    for j in reversed(range(len(sites))):
        end = start + j
        if sites[j] < end:
            word.extend(rectangle(sites[j],1,end-sites[j],n))
    for j, site in enumerate(sites):
        end = start + j
        if site > end:
            word.extend(rectangle(end,site-end,1,n))
    return word


def packed(r, marks, p):
    f = len(marks)
    q = f-p
    n = 2*r+f
    b = r+p
    y = [z - i for i, z in enumerate(marks)]
    assert r >= 6 and 0 <= p <= f and list(marks) == sorted(set(marks))
    assert all(0 <= v <= 2*r for v in y)
    src = gather([z-n for z in marks[p:]] + list(marks[:p]), -q, n)
    dst = gather([z+b-n for z in marks], -q, n)
    source_travel = y[:p] + [2*r-v for v in y[p:]]
    toll = sum(omega(1,s) + omega(1,abs(v-r)) for s,v in zip(source_travel,y))
    extra = 2*(sum(max(0,v-r) for v in y[:p]) + sum(max(0,r-v) for v in y[p:]))
    assert 3*(len(src) + len(dst)) == f*r+extra+toll
    marked = set(marks)
    live = [z for z in range(n) if z not in marked]
    return live, src, dst


def board_with_orders(n, b, live, left, right):
    """Both lists give the order of the images within the opposite live half."""
    r = len(live) // 2
    sigma = list(range(n))
    for j in range(r):
        sigma[live[j]] = live[r + left[j]]
        sigma[live[r+j]] = live[right[j]]
    return [(z + b) % n for z in sigma]


def endpoints(r, marks, left, right, p):
    f = len(marks)
    q = f-p
    n = 2*r+f
    live, src, dst = packed(r, marks,p)
    board = board_with_orders(n,r+p,live,left,right)
    before = replay(board, src)
    after = replay(range(n), dst)
    by_rank = {value: i for i, value in enumerate(after)}
    packed_map = [by_rank[x] for x in before]
    mark_pos = [(j-q) % n for j in range(f)]
    assert [packed_map[x] for x in mark_pos] == mark_pos[p:] + mark_pos[:p]
    assert packed_map[p:p+r] == [p+j for j in left]
    assert packed_map[p+r:p+2*r] == [p+r+j for j in right]
    return board, src, dst


def reversal_case(r, marks, p):
    q = len(marks)-p
    n = 2*r+p+q
    rev = list(reversed(range(r)))
    board, src, dst = endpoints(r, marks, rev, rev,p)
    middle = rectangle(-q,q,p,n) + reverse_line(r,p,n) + reverse_line(r,p+r,n)
    word = src + middle + undo(dst)
    assert replay(board,word) == list(range(n))
    toll = 3*(len(src)+len(dst))-len(marks)*r
    assert 3*len(word) == (r+p)*(r+q)-r+omega(p,q)+toll+4*(comb(r,2)%3)
    if toll == 0 and r % 3 == 0 and (min(p,q)>=2 or p*q%3 == 0):
        adj = (r+p)*(r+q)-r
        assert len(word) == adj//3+adj%3
    return len(word)


def cut_checks():
    cases = 0
    for n in (6, 8):
        t = n//2
        for m in range(1, t):
            r = t-m
            for marks in combinations(range(n), 2*m):
                live = [i for i in range(n) if i not in marks]
                k = sum(i < t for i in marks)
                for perm in permutations(range(2*r)):
                    e = sum(j < r for j in perm[:r])
                    sigma = list(range(n))
                    for i,j in zip(live, perm):
                        sigma[i] = live[j]
                    # At the half-turn, an exit corresponds to a relative
                    # target lying inside the original source half.
                    h = sum(i < t for i in sigma[:t])
                    assert h <= m+abs(k-m)+e
                    if e == 0:
                        assert h == m+abs(k-m)
                    cases += 1
    rng = Random(12018)
    for _ in range(1000):
        t = rng.randrange(5, 100)
        n = 2*t
        m = rng.randrange(1,t)
        r = t-m
        marks = sorted(rng.sample(range(n),2*m))
        marked = set(marks)
        live = [i for i in range(n) if i not in marked]
        mark_targets, targets = marks[:], live[:]
        rng.shuffle(mark_targets)
        rng.shuffle(targets)
        sigma = dict(zip(marks+live,mark_targets+targets))
        k = sum(i<t for i in marks)
        first = set(live[:r])
        e = sum(i in first for i in targets[:r])
        b = rng.randrange(n)
        h = sum((sigma[i]+b) % n >= t for i in range(t))
        assert h <= m+abs(k-m)+e+abs(b-t)
        cases += 1
    return cases


def verification():
    rng = Random(301826)
    for w in range(6,65):
        word = reverse_line(w, 0, w)
        assert replay(reversed(range(w)), word) == list(range(w))
        assert 3*len(word) == comb(w,2)+2*(comb(w,2)%3)
    checked = turns = 0
    for r in (6,9,12,15,18,30,45):
        for m in (3,6,9,15):
            for _ in range(16):
                y = sorted(3*rng.randrange(r//3+1) for _ in range(m))
                y += sorted(r+3*rng.randrange(r//3+1) for _ in range(m))
                marks = [v+i for i,v in enumerate(y)]
                left, right = list(range(r)), list(range(r))
                rng.shuffle(left)
                rng.shuffle(right)
                endpoints(r, marks, left, right,m)
                turns += reversal_case(r, marks,m)
                checked += 1
    assert reversal_case(9,(0,4,8,12,19,23),3) == 45
    offsets = more_turns = other_splits = other_turns = 0
    for r in (6,7,8,9,12,15,24):
        for p in range(10):
            for q in range(10):
                for step in sorted({1,3} if r%3==0 else {1}):
                    y = sorted(step*rng.randrange(r//step+1) for _ in range(p))
                    y += sorted(r+step*rng.randrange(r//step+1) for _ in range(q))
                    marks = [v+j for j,v in enumerate(y)]
                    more_turns += reversal_case(r,marks,p)
                    left, right = list(range(r)), list(range(r))
                    rng.shuffle(left)
                    rng.shuffle(right)
                    endpoints(r, marks, left, right,p)
                    offsets += 1
                    if p != q:
                        other_turns += reversal_case(r,marks,q)
                        endpoints(r,marks,left,right,q)
                        other_splits += 1
    id6 = tuple(range(6))
    local = {id6: ()}
    q = deque([id6])
    while q:
        u = q.popleft()
        for g in (1,-1,2,-2,3,-3):
            v = tuple(replay(u, [g]))
            if v not in local:
                local[v] = (-g,) + local[u]
                q.append(v)
    assert len(local) == 720 and max(map(len,local.values())) == 6
    orders = list(local)
    marks = (0,1,5,9,16,17)
    for i, left in enumerate(orders):
        right = orders[(287*i+61)%720]
        p, src, dst = endpoints(6, marks, left, right,3)
        word = src + exchange(-3,3,3,18) + shift(local[left],3,18) + shift(local[right],9,18) + undo(dst)
        assert replay(p,word) == list(range(18)) and 3*len(word) <= 9**2-6+6
    print(f"{cut_checks()} half-cut checks; {checked} aligned central reversals in {turns} turns; {offsets} matching-offset and gap tests in {more_turns} turns; {other_splits} other offsets in {other_turns} turns; 720 paired S6 orders; the asymmetric 24-site example has distance 45.")


if __name__ == "__main__":
    verification()
