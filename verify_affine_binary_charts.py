"""Check the two binary gatherings for an affine 321-avoiding minimum lift."""

from functools import cache
from random import Random

from verify_two_way_lifts import (
    H, cap, increasing_prices, increasing_rate, is_covered, ordinary_choices,
)
from wrapped4_binary_excess import binary_bound, binary_word
from wrapped4_general import shifted, undo
from wrapped4_single_site import turn
from wrapped4_subsequence_sort import insertion_word


def gathered_word(sites, exceptional, n):
    selected = set(sites)
    bits = ''.join('0' if i in selected else '1' for i in range(n))
    moves = binary_word(bits)
    before = [j for j,i in enumerate(sorted(sites)) if i in exceptional]
    after = [j for j,i in enumerate(sites) if i in exceptional]
    assert [i for i in sites if i in exceptional] == sorted(exceptional)
    assert [i for i in sites if i not in exceptional] == sorted(selected-exceptional)
    for i,j in zip(before, after):
        if j < i:
            moves.extend(insertion_word(i,j))
    for i,j in reversed(list(zip(before, after))):
        if i < j:
            moves.extend(insertion_word(i,j))
    return moves


def split_chart(delta, b, seam):
    n = len(delta)
    data = [delta[(j+seam)%n] for j in range(n)]
    front, back = [], []
    ex_front, ex_back = set(), set()
    for i,d in enumerate(data):
        lifted = i+d-b+(n if d < 0 else 0)
        target = lifted % n
        crosses = not 0 <= lifted < n
        if (d < 0) != crosses:
            front.append((target,i))
            if d > 0:
                ex_front.add(i)
        else:
            back.append(target)
            if d < 0:
                ex_back.add(target)
    assert len(front) == b
    return [i for _,i in sorted(front)], ex_front, back, ex_back


def physical_check(delta, b):
    n = len(delta)
    positives = [d for d in delta if d > 0]
    p = len(positives)
    q = n-p
    L = sum(positives)
    charts = [split_chart(delta, b, t) for t in range(n)]
    seam = min(range(n), key=lambda t: len(charts[t][1]))
    front, e_front, back, e_back = charts[seam]
    assert sum(len(z[1]) for z in charts) == p*b-L
    assert all(len(z[3])-len(z[1]) == q-b for z in charts)
    on_front = gathered_word(front, e_front, n)
    on_back = gathered_word(back, e_back, n)
    local = on_front+list(shifted(undo(on_back),b,n))
    x = [(i+d)%n for i,d in enumerate(delta)]
    for m in shifted(local, seam, n):
        turn(x, abs(m)-1, 4, 1 if m > 0 else -1)
    assert x == list(range(n))
    allowance = binary_bound(b,n-b)+binary_bound(n-b,b)+14*(len(e_front)+len(e_back))
    assert 3*len(local)-L <= allowance
    return len(local)


def random_lift(n, rng):
    p = rng.randrange(2,n-1)
    q = n-p
    positions = sorted(rng.sample(range(n),p))
    targets = sorted(rng.sample(range(n),p))
    pos = set(positions)
    dst = set(targets)
    neg = [i for i in range(n) if i not in pos]
    end = [i for i in range(n) if i not in dst]
    winding = rng.randint(0,(p*q+n-1)//n)
    displacement = [0]*n
    for a,b,r in ((positions,targets,winding),(neg,end,-winding)):
        for j,i in enumerate(a):
            rounds, k = divmod(j+r,len(a))
            displacement[i] = b[k]+n*rounds-i
    if (any(displacement[i] <= 0 for i in positions) or
        any(displacement[i] >= 0 for i in neg) or
        max(displacement)-min(displacement) > n):
        return None
    assert sum(displacement) == 0
    return displacement


def finite_bounds():
    inc = increasing_rate(increasing_prices())

    @cache
    def ordered(n,s):
        return min(inc(s), inc(n-s), binary_bound(s,n-s))

    @cache
    def marked(n,s,e):
        # The two subsequences are increasing. Each exceptional entry
        # can be inserted at its rank across ordinary entries alone.
        return min(H(s), ordered(n,s)+14*e, s+13*(e+1))

    def best(n,u,v,p,L):
        q = n-p
        A, B = p*u-L, q*v-L
        d = n-u-v
        bounds = [ordinary_choices(n,u,v)]
        for r,s,pop,left,right in [(u,v,p,A,B),(v,u,q,B,A)]:
            if left == 0 and (r%3 == 0 or (n-pop-r >= (4 if r%3 == 1 else 2))):
                return 0  # Prior uniform-height theorems already cover this input.
            if r%3 == 0:
                bounds.append(16*left+6)
            if left < n:
                bounds.append(ordered(n,r)+H(n-r-int(pop>2*left)))
            if left+right < n:
                free = int(pop>2*left+right)
                bounds.append(ordered(n,r)+ordered(n-free,s-free)+H(d))
        for b in range(u,n-v+1):
            e = (p*b-L)//n
            bounds.append(marked(n,b,e)+marked(n,n-b,e+q-b))
        return min(bounds)

    results = {}
    for d in range(3,8):
        left = []
        for n in range(20,164):
            for u in range((n-d+1)//2,n-d):
                v = n-d-u
                general = ordinary_choices(n,u,v)
                for p in range(v,n-u+1):
                    top = min(p*u,(n-p)*v)
                    for L in range(max(0,3*cap(n)-general),top+1):
                        if n == 20 and L%2 == 0:
                            continue
                        if not is_covered(n,L,general) and not is_covered(n,L,best(n,u,v,p,L)):
                            left.append((n,u,v,p,L))
        results[d] = left
    return results


if __name__ == '__main__':
    rng = Random(22112026)
    lengths = []
    while len(lengths) < 600:
        n = rng.randrange(12,75)
        d = random_lift(n,rng)
        if d:
            lengths.append(physical_check(d,rng.randint(max(d),n+min(d))))
    print('Replayed',len(lengths),'two-gather words containing',sum(lengths),'turns')
    for d,cases in finite_bounds().items():
        print('Range deficit',d,'residual tuples',len(cases),'largest size',
              max((row[0] for row in cases), default=0))
