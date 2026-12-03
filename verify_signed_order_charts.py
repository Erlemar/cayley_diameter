"""Complementary-width charts with arbitrary order within each direction."""

from bisect import bisect_left
from itertools import permutations
from random import Random

from wrapped4_binary_excess import binary_bound
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_single_site import turn
from wrapped4_subsequence_sort import gathered_word, increasing_subsequence


def periodic_deletions(w, sites):
    n = len(w)
    longest = 0
    for start in sites:
        tails = []
        for j in range(start+1,start+n):
            i = j%n
            value = w[i]+n*(j//n)
            if i not in sites or not w[start] < value < w[start]+n:
                continue
            t = bisect_left(tails,value)
            if t == len(tails):
                tails.append(value)
            else:
                tails[t] = value
        longest = max(longest,1+len(tails))
    return len(sites)-longest


def adjacent_cost(sites):
    return sum(s-sum(t < s for t in sites[:i]) for i,s in enumerate(sites))


def verify_chart(w, positive, physical):
    n = len(w)
    negative = set(range(n))-positive
    p,q = len(positive),len(negative)
    if not p or not q:
        return None
    delta = [v-i for i,v in enumerate(w)]
    L = sum(outgoing_counts(w))
    S = sum(delta[i] for i in positive)
    K = L-S
    h = p*q-S
    A = sum(max(delta[i]-q,0) for i in positive)
    B = sum(max(-delta[i]-p,0) for i in negative)
    same = sum(abs((w[j]-w[i])//n) for i in range(n) for j in range(i+1,n)
               if (i in positive) == (j in positive))
    assert h >= 0 and K == same and A+B <= K
    relative = [v-q+n*(i in negative) for i,v in enumerate(w)]
    assert sum(outgoing_counts(relative)) == h+K
    k = periodic_deletions(w, positive)+periodic_deletions(w,negative)
    assert k <= K
    if A+B >= n:
        return None
    max_e = (h+min(A,B))//(n-A-B)
    good = []
    for seam in range(n):
        front, back = [], []
        crossings = 0
        for j in range(n):
            i = (seam+j)%n
            t = j+delta[i]-q
            if not -n <= t < n:
                break
            if t < 0:
                front.append((t%n,j))
                crossings += i in positive
            else:
                back.append(t)
        else:
            assert len(front) == q
            sites = [i for _,i in sorted(front)]
            assert adjacent_cost(sites)+adjacent_cost(back) == L
            tau = sum(len(s)-len(increasing_subsequence(s)) for s in (sites,back))
            assert tau <= k+2*crossings
            good.append((crossings,seam,sites,back))
    assert len(good) >= n-A-B
    e,seam,front,back = min(good)
    assert e <= max_e
    if not physical:
        return 0
    first,second = gathered_word(front,n), gathered_word(back,n)
    word = first+list(shifted(undo(second),q,n))
    x = [v%n for v in w]
    for m in shifted(word,seam,n):
        turn(x,abs(m)-1,4,1 if m > 0 else -1)
    assert x == list(range(n))
    assert 3*len(word) <= L+2*binary_bound(p,q)+14*(k+2*max_e)
    return len(word)


def verify():
    count = 0
    for n in range(4,8):
        for order in permutations(range(n)):
            w = minimum_lift(order)
            for include_zero in (False, True):
                P = {i for i,v in enumerate(w) if v > i or (v == i and include_zero)}
                if verify_chart(w,P,False) is not None:
                    count += 1
    rng = Random(20261122)
    words = total = overshoot = 0
    while words < 400:
        n = rng.randrange(12,70)
        x = list(range(n))
        rng.shuffle(x)
        w = minimum_lift(x)
        P = {i for i,v in enumerate(w) if v > i or (v == i and rng.randrange(2))}
        length = verify_chart(w,P,True)
        if length is not None:
            total += length
            overshoot += any(v-i > n-len(P) or i-v > len(P) for i,v in enumerate(w))
            words += 1
    print('Verified',count,'small signed charts and replayed',words,'physical words,',
          total,'turns;',overshoot,'inputs overshoot a complementary width')


if __name__ == '__main__':
    verify()
