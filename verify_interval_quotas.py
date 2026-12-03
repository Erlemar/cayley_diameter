"""Check the local quota inequality and its large-component application."""
from bisect import bisect_left
from functools import cache
from random import Random

from wrapped4_binary_excess import binary_bound
from wrapped4_general import undo
from wrapped4_intervals import check
from wrapped4_subsequence_sort import gathered_word


def deletions(seq):
    piles = []
    for x in seq:
        k = bisect_left(piles, x)
        if k == len(piles):
            piles.append(x)
        else:
            piles[k] = x
    return len(seq)-len(piles)


def rounding(quotas, residues, phase):
    accumulated = phase
    answer = []
    for quota, residue in zip(quotas, residues):
        after = accumulated + quota - residue
        answer.append(residue + 3*(after//3 - accumulated//3))
        accumulated = after
    assert sum(answer) == sum(quotas)
    return answer


def verify_physical(rng):
    turns = checks = 0
    for sample in range(240):
        n = rng.randrange(12, 52)
        if sample % 2:
            first = sorted(rng.sample(range(n), rng.randrange(3,n-2)))
            second = sorted(rng.sample(range(n), len(first)))
            other = sorted(set(range(n))-set(second))
            sigma = list(range(n))
            for i, j in zip(first, second):
                sigma[i] = j
            for i, j in zip(sorted(set(range(n))-set(first)), other):
                sigma[i] = j
        else:
            sigma = rng.sample(range(n), n)
        right = sorted((i for i in range(n) if sigma[i]>i or
                        (sigma[i]==i and rng.randrange(2))), key=lambda i: i-sigma[i])
        left = sorted(set(range(n))-set(right), key=lambda i: i-sigma[i])
        q, p = len(right), len(left)
        if min(q,p) < 2:
            continue
        order = right + left
        travel = sum(sigma[i]-i for i in right)
        inv = sum(x>y for i,x in enumerate(sigma) for y in sigma[i+1:])
        old_loss = deletions([sigma[i] for i in sorted(right)]) + deletions([sigma[i] for i in sorted(left)])
        for delta in range(-2, 3):
            e = q+delta
            selected = set(order[:e])
            front = sorted(selected, key=sigma.__getitem__)
            back = [sigma[i] for i in range(n) if i not in selected]
            actual_loss = deletions(front)+deletions(back)
            assert actual_loss <= old_loss+abs(delta)
            displacement = sum(sigma[i]-i for i in selected)
            damage = travel-displacement
            if delta:
                assert 0 <= damage <= abs(delta)*travel//(q if delta<0 else p)
            first = gathered_word(front,n)
            second = undo(gathered_word(back,n))
            check((tuple(sigma),e,first,second))
            length = len(first)+len(second)
            assert 3*length-e*(n-e) <= inv-2*displacement+2*binary_bound(e,n-e)+14*actual_loss
            turns += length
            checks += 1
    return checks, turns


@cache
def mean_charge_thirds(w, q, c, residue):
    """An integer upper bound on three times the mean charge of a large piece."""
    h = w-c
    p = w-q
    if not residue:
        return -3*h+6*binary_bound(q,p)
    r = residue
    loss = (2*r*(3-r)*h*w)//(p*q)
    return (-3*h + loss + 2*r*binary_bound(q+r-3,p-r+3) +
            2*(3-r)*binary_bound(q+r,p-r) + 28*r*(3-r))


def main():
    rng = Random(195305)
    physical, turns = verify_physical(rng)
    for _ in range(2000):
        quotas = [rng.randrange(5, 70) for _ in range(rng.randrange(1,22))]
        residues = [0]*(len(quotas)-1)+[sum(quotas)%3]
        samples = [rounding(quotas,residues,phase) for phase in range(3)]
        for j,q in enumerate(quotas):
            values = [s[j] for s in samples]
            assert sum(values) == 3*q
            assert all(abs(v-q)<=2 and (v-residues[j])%3==0 for v in values)
    count = 0
    for c in (5,6):
        for width in range(194+2*(c-1),320):
            for q in range(c,width-c+1):
                for r in range(3):
                    assert mean_charge_thirds(width,q,c,r) <= -33
                    count += 1
    for count_components in range(20,51):
        assert any((count_components-6*b)%5 == 0 for b in range(count_components//6+1))
    print(f"Checked {count} charge inequalities and 2,000 joint roundings.")
    print(f"Replayed {physical} arbitrary and two-color interval charts, totaling {turns} turns.")


if __name__ == "__main__":
    main()
