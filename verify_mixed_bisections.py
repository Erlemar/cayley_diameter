"""Verify the sharp adjacent result and the four-cycle bound with arbitrary misplaced labels."""
from itertools import permutations
from math import comb
from random import Random

from verify_boundary_selection import allowance, front
from verify_interval_endpoint_layers import inversions
from verify_one_offset_intervals import linear_radius, target
from verify_triple_tiles import turn
from wrapped4_general import minimum_lift, outgoing_counts, shifted
from wrapped4_runs import rectangle


def binary_cost(t):
    return min(allowance(t), t+(11,13,12)[t % 3])


def square_excess(t):
    return 14 if t == 1 else 2*((t*t) % 3)


def excess(r, l):
    return (6 + sum(2*(allowance(s)+binary_cost(s))+square_excess(s) for s in (l, r-l)))


def bound(n, r):
    return (n*n//4-n//2+r+max(excess(r, l) for l in range(r+1)))//3


def padded_front(order, wanted, physical):
    if not physical or not wanted:
        return front(order, wanted, physical)
    # Six exterior cells supply any padding needed by the literal singleton words.
    padding = tuple(object() for _ in range(6))
    arranged, area, moves = front(tuple(order)+padding, wanted, True)
    assert arranged[-6:] == padding
    return arranged[:-6], area, moves


def split_off(order, prefix, suffix, physical, right_first=False):
    if right_first:
        result, a, m = split_off(tuple(reversed(order)), tuple(reversed(suffix)),
                                 tuple(reversed(prefix)), physical)
        return tuple(reversed(result)), a, m
    partial, area, moves = padded_front(order, prefix, physical)
    tail, a, m = padded_front(tuple(reversed(partial[len(prefix):])),
                              tuple(reversed(suffix)), physical)
    tail = tuple(reversed(tail))
    return tuple(prefix)+tail, area+a, moves+m


def data(x, a):
    p = [i for i in range(a) if x[i] >= a]
    q = [i for i in range(a,len(x)) if x[i] < a]
    assert len(p) == len(q)
    pp = sorted(p, key=lambda i:x[i]-i, reverse=True)
    qq = sorted(q, key=lambda i:i-x[i], reverse=True)
    sums = [x[i]-i+j-x[j] for i, j in zip(pp,qq)]
    l = sum(z > len(x) for z in sums)
    assert sums == sorted(sums, reverse=True)
    return p, q, set(pp[:l]), set(qq[:l]), sums


def check(x, a, physical=False, alternate=False, whole=False):
    n = len(x)
    p, q, left, right, sums = data(x, a)
    if whole:
        if sum(sums)>n*len(p):
            left, right = set(p), set(q)
        else:
            left, right = set(), set()
    r, l = len(p), len(left)
    low, high = list(range(a)), list(range(a,n))
    pl, pr = [x[i] for i in p if i in left], [x[i] for i in p if i not in left]
    ql, qr = [x[i] for i in q if i not in right], [x[i] for i in q if i in right]
    if alternate:
        pl, qr = sorted(pl), sorted(qr)
    layouts = [split_off(x[:a],pl,pr,physical), split_off(x[a:],ql,qr,physical,alternate),
               split_off(low,qr,ql,physical,alternate), split_off(high,pr,pl,physical)]
    source = layouts[0][0]+layouts[1][0]
    dest = layouts[2][0]+layouts[3][0]
    stable_area = sum(t[1] for t in layouts)
    moves = sum(t[2] for t in layouts)
    board = list(source)
    for start, size in ((a-(r-l),r-l),(n-l,l)):
        if size == 0:
            continue
        slots = [(start+i)%n for i in range(2*size)]
        desired = [board[i] for i in slots[size:]+slots[:size]]
        if physical:
            word = list(shifted(rectangle(size,size,0),start,n))
            for move in word:
                turn(board, move, cyclic=True)
            assert [board[i] for i in slots] == desired
            assert 3*len(word) <= size*size+square_excess(size)
            moves += len(word)
        else:
            for i,v in zip(slots,desired):
                board[i]=v
    cores = [range(l,a-(r-l)),range(a+r-l,n-l)]
    membership = set(cores[0]) | set(cores[1])
    assert all(board[i]==dest[i] for i in range(n) if i not in membership)
    ordinary = 0
    for cells in cores:
        labels = [board[i] for i in cells]
        assert sorted(labels) == [dest[i] for i in cells]
        ordinary += inversions(labels)
    base = stable_area+l*l+(r-l)*(r-l)
    lift = [v-n*(i in left)+n*(i in right) for i,v in enumerate(x)]
    assert sum(outgoing_counts(lift)) == base+ordinary
    mark_inversions = inversions([x[i] for i in p])+inversions([x[i] for i in q])
    spread = abs(sum(sums)-r*n) if whole else sum(abs(t-n) for t in sums)
    advantage = spread-mark_inversions
    assert advantage >= 0
    assert (base+sum(comb(len(c),2) for c in cores) == comb(a,2)+comb(n-a,2)+r-advantage)
    if not whole and len(cores[0]) == len(cores[1]) == 0:
        displacements = [v-i for i,v in enumerate(lift)]
        assert max(displacements)-min(displacements) <= n
        assert sum(outgoing_counts(minimum_lift(x))) == n*n//4-advantage
    return moves


def main():
    tests = cases = moves = 0
    for n in range(4,9):
        a=n//2
        highs = [-1]*(a+1)
        for x in permutations(range(n)):
            check(x,a)
            check(x,a,alternate=True)
            r=sum(v>=a for v in x[:a])
            highs[r]=max(highs[r],sum(outgoing_counts(minimum_lift(x))))
            tests+=1
        assert highs==[n*n//4-a+r for r in range(a+1)]
    rng=Random(20261123)
    for n in range(32,102):
        for _ in range(7):
            a=rng.randint(12,n-12)
            r=rng.randint(0,min(a-12,n-a-12))
            low,high=rng.sample(range(a),a),rng.sample(range(a,n),n-a)
            p,q=low[:r],high[:r]
            first,second=low[r:]+q,high[r:]+p
            rng.shuffle(first);rng.shuffle(second)
            moves+=check(first+second,a,True)
            cases+=1
    n=1000
    last=next(r for r in range(200) if bound(n,r)>target(n))-1
    assert last==58
    print(f'Exhausted {tests:,} small permutations, including every crossing count. Replayed {moves:,} moves on {cases} larger examples.')
    print(f'On 1,000 sites, every board with at most {last} outgoing labels from some aligned half meets {target(n):,}.')
    large = more_moves = 0
    for n in range(24,87):
        for trial in range(6):
            a = n//2 if trial%2 == 0 else rng.randint(6,n-6)
            r = min(a,n-a) if trial<3 else rng.randint(0,min(a,n-a))
            low, high = rng.sample(range(a),a), rng.sample(range(a,n),n-a)
            first, second = low[r:]+high[:r], high[r:]+low[:r]
            rng.shuffle(first)
            rng.shuffle(second)
            more_moves += check(first+second,a,True,True)
            large += 1
    print(f'Checked the two ordered routes on {large} further boards with {more_moves:,} physical turns.')
    monotone = monotone_turns = 0
    for n in range(30,86):
        a = n//2
        for _ in range(3):
            r = rng.randrange(a+1)
            low, high = rng.sample(range(a),a), rng.sample(range(a,n),n-a)
            first, second = low[r:]+high[:r], high[r:]+low[:r]
            rng.shuffle(first)
            rng.shuffle(second)
            h = iter(sorted(high[:r]))
            l = iter(sorted(low[:r]))
            x = [v if v<a else next(h) for v in first]+[v if v>=a else next(l) for v in second]
            monotone_turns += check(x,a,True,True,True)
            monotone += 1
    def monotone_bound(r):
        c = 500-r
        core = 3*linear_radius(c)-comb(c,2)
        return (250000-500+r+2*core+4*min(binary_cost(r),binary_cost(c))+square_excess(r))//3
    assert next(r for r in range(150) if monotone_bound(r)>target(1000)) == 91
    print(f'Checked {monotone} monotone crossing groups with {monotone_turns:,} turns and the threshold of 90.')


if __name__=='__main__':
    main()
