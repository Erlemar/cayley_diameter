"""Check the restricted choice of winding labels and the four stable gatherings in (499)--(502)."""
from itertools import permutations
from functools import lru_cache
from math import comb
from random import Random

from verify_interval_endpoint_layers import inversions, stable_gather


def front(order, wanted, physical):
    return stable_gather(order, 0, wanted, physical)


def back(order, wanted, physical):
    result, area, price = front(tuple(reversed(order)), tuple(reversed(wanted)), physical)
    return tuple(reversed(result)), area, price


def boundary_data(u, e):
    w = len(u)
    k = e + 1
    fixed = set(u[:k]) | set(range(w - k, w))
    chosen = sorted((i for i, x in enumerate(u) if x in fixed),
                    key=lambda i: u[i] - i, reverse=True)[:e]
    selected = sorted(u[i] for i in chosen)
    core = sorted(set(u) - fixed, reverse=True)
    source = iter(core)
    completed = tuple(v if v in fixed else next(source) for v in u)
    return k, fixed, chosen, selected, completed


def layout(u, e, selected, k, physical):
    w = len(u)
    first, s1, p1 = front(u, selected, physical)
    target, s2, p2 = back(tuple(range(w)), selected, physical)
    left, right = first[e:], target[:w-e]
    prefix = tuple(v for v in u[:k] if v not in selected)
    assert left[:len(prefix)] == prefix
    suffix = tuple(v for v in right if v >= w-k and v not in prefix)
    source_tail, s3, p3 = back(left[len(prefix):], suffix, physical)
    target_tail, s4, p4 = front(right, prefix, physical)
    full_source = prefix + source_tail
    assert full_source[:len(prefix)] == target_tail[:len(prefix)]
    assert not suffix or full_source[-len(suffix):] == target_tail[-len(suffix):] == suffix
    c = len(left) - len(prefix) - len(suffix)
    assert sorted(full_source[len(prefix):len(prefix)+c]) == list(target_tail[len(prefix):len(prefix)+c])
    return s1+s2+s3+s4, p1+p2+p3+p4, c


def check(u, e, physical=False):
    w = len(u)
    k, fixed, chosen, selected, completed = boundary_data(u, e)
    area, price, c = layout(u, e, selected, k, physical)
    max_area = comb(w, 2) - e*(w-e) + e
    displacement_sum = sum(u[i]-i for i in chosen)
    restricted_bound = e*(w-e) + inversions(completed) - 2*displacement_sum
    assert area + comb(c, 2) <= restricted_bound <= max_area
    if physical:
        assert 3*price <= area + 14*(e + len(fixed))
    return price


def allowance(s):
    initial = [0,14,14,14,14,14,14,16,26,28,28,28,28,30,32,38,40,42,42,42,44,46,50,52,54,56,
               56,58,60,62,64,66,68,70,70]
    if s < 26:
        return initial[s]
    return initial[26+(s-26)%9] + 16*((s-26)//9)


@lru_cache(None)
def local_excess(e):
    # Two prefix/suffix sizes vary with which endpoint labels were chosen for the rotation.
    # A' has at most e+1 labels. Q' has at most e+1. Together they contain at most e+2.
    if not e:
        return 3
    k = e+1
    ab = max(allowance(a)+allowance(b) for a in range(k+1)
             for b in range(min(k,e+2-a)+1))
    binary = 0 if not e else min(allowance(e), e+(11,13,12)[e%3])
    return e+3+allowance(e)+binary+ab


def exact_bound(n, s, imbalance=0):
    h, d = divmod(n, 2)
    a, b = h-imbalance, h+d+imbalance
    def excess(a, b):
        return 0 if not a or not b or a*b%3==0 else 2*(a*b%3)+6*(min(a,b)==1)
    values = []
    for j in range(s+1):
        k = s-j
        if a < 2*j+14 or b < 2*k+14:
            continue
        v = imbalance-(k-j)
        values.append((n*n//4-h+v*(v+d)+local_excess(j)+local_excess(k)
                       +excess(a-j,k)+excess(b-k,j))//3)
    return min(values)


def main():
    small = count = moves = 0
    for w in range(2, 9):
        for u in permutations(range(w)):
            for e in range(1, w//2+1):
                check(u, e)
                small += 1
    rng = Random(20261123)
    for w in range(24, 76):
        for _ in range(10):
            u = tuple(rng.sample(range(w), w))
            e = rng.randrange(1, (w-14)//2+1)
            moves += check(u, e, True)
            count += 1
    for e in range(1, 191):
        assert 9*local_excess(e) <= 50*e+506
    for w in range(2,80):
        for e in range(1,w//2+1):
            boundary = w-2*e
            sharp = tuple(range(boundary,w))+tuple(reversed(range(boundary)))
            _, _, chosen, _, _ = boundary_data(sharp,e)
            assert e*(w-e)+inversions(sharp)-2*sum(sharp[i]-i for i in chosen) == comb(w,2)-e*(w-e)+e
    n = 1000
    last = next(s for s in range(4, 150) if exact_bound(n, s) > (n*n+15)//12) - 1
    all_widths = next(s for s in range(4,100) if any(exact_bound(n,s,m) > (n*n+15)//12
                      for m in range(s+1))) - 1
    assert (last,all_widths) == (72,70)
    print(f'Checked {small:,} small boundary choices and {moves:,} physical gathering moves over {count} larger inputs.')
    print(f'All offsets through {last} on 1,000 sites pass the discrete allowance. The next gives {exact_bound(n,last+1)}.')
    print(f'All shorter widths from 500-s to 500 pass at every offset s through {all_widths}.')


if __name__ == '__main__':
    main()
