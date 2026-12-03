"""Check fixed-destination bounds when both diagonal histograms repeat."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from random import Random

from verify_fixed_label_bound import q_value
from verify_reflection_energy import circular_triples


def repeats(histogram):
    n = len(histogram)
    return next(n // s for s in range(1, n + 1) if n % s == 0 and
                all(v == histogram[(i + s) % n] for i, v in enumerate(histogram)))


def lower_defect(n, minus, plus):
    """Return a lower bound on the minimum footrule minus inversions over all phases."""
    s = n // minus
    reflected_travel = Fraction(n*n*(plus*plus - plus % 2), 4*plus*plus)
    baseline = Fraction(n-1, 2) - Fraction(s*s-1, 6)
    gamma = reflected_travel / 6
    candidates = [baseline + gamma]
    if minus % 2 == 0:
        half = n // 2
        concentration = Fraction(n*n+2, 12) - Fraction(n, 2)
        # The two displacement classes each have half the labels.
        loss = Fraction(8*(n-1), n)
        half_baseline = Fraction(n-1, 2) - Fraction(half*half-1, 6)
        candidates.append(half_baseline + gamma + (concentration-gamma)/loss)
    return max(candidates)


def threshold(n):
    top = n*n//4
    cap = (top+4)//3
    excess = min(Fraction(16*n+204, 9), Fraction(67*n+1046+13*(n%2), 45))
    return (top+excess-3*(cap+1)).__floor__()


def cutoffs():
    failed = Counter()
    for n in range(21, 1000):
        # A repeating residue list at even n needs an even period, since its
        # labeled differences (and sums) must add to zero modulo n.
        orders = [k for k in range(2, n+1) if n%k == 0 and (n%2 or (n//k)%2 == 0)]
        for minus in orders:
            for plus in orders:
                if lower_defect(n, minus, plus) <= threshold(n):
                    name = 'three or more' if minus >= 3 else ('two, even' if plus%2 == 0 else 'two, odd')
                    failed[name] = n
    # The lower envelope increases faster than 3n/2+24 from here onward.
    def margin(n):
        return Fraction(n*n,864)+Fraction(7*n-5,16)-Fraction(3*n,2)-24
    assert margin(1000)>0 and margin(1001)>margin(1000)
    assert dict(failed)=={'three or more':66,'two, even':212,'two, odd':912}
    print('Last unexcluded sizes by histogram repetitions', sorted(failed.items()), flush=True)
    return failed


def discrepancy(values):
    level = low = high = 0
    counts = Counter(values)
    for j in range(len(values)):
        level += counts[j]-1
        low,high=min(low,level),max(high,level)
    return high-low


def interval_controls(p, a, z):
    n=len(p)
    top=n*n//4
    minus,plus=discrepancy(a),discrepancy(z)
    defects=[q_value([(y+t)%n for y in p]) for t in range(n)]
    near_travel=min(sum(min((x+t)%n,(-x-t)%n) for x in z) for t in range(n))
    assert 2*near_travel>=2*top-n*plus
    assert (12*n*min(defects)>=2*n*top+6*n*(n-1)-n*n*plus-12*minus*top)
    assert n*(max(defects)-min(defects))<=2*minus*top
    for t in range(n):
        adjacent=max(b*(n-b)-defects[(t-b)%n] for b in range(n))
        assert 2*n*adjacent>=n*top-4*minus*top


def interval_thresholds():
    last = {}
    for slack in (12,13,14,15):
        last[slack] = max(n for n in range(2*slack,2400)
                          if (Fraction(n*n//4,6)+Fraction(n-1,2)-
                              Fraction(n*(n//2-slack),12))<=threshold(n))
    assert last=={12:1642,13:196,14:104,15:70}
    # At n >= 2400 even the least slack gives q* >= 3n/2 - 13/24.
    assert Fraction(3*2400,2)-Fraction(13,24) > Fraction(67*2400+1059,45)-5
    assert Fraction(3,2)>Fraction(67,45)
    print('Last unexcluded sizes by interval slack',last,flush=True)


def control(p, all_phases=False):
    n = len(p)
    a = [(y-i) % n for i,y in enumerate(p)]
    z = [(y+i) % n for i,y in enumerate(p)]
    minus, plus = (repeats([values.count(j) for j in range(n)]) for values in (a,z))
    if all_phases:
        interval_controls(p,a,z)
    if max(minus,plus) < 2:
        return 0
    gamma = Fraction(circular_triples([(-y)%n for y in p]), n)
    if plus > 1:
        smallest = min(sum(min((x+t)%n, (-x-t)%n) for x in z) for t in range(n))
        assert 6*gamma >= smallest >= Fraction(n*n*(plus*plus-plus%2), 4*plus*plus)
    if minus < 2:
        return 0
    defects = [q_value([(y+t)%n for y in p]) for t in range(n)]
    assert min(defects) >= lower_defect(n,minus,plus)
    if minus % 2:
        return 0
    h = n//2
    for t in range(h) if all_phases else [defects.index(min(defects)) % h]:
        e = [((x+t+h//2) % h)-h//2 for x in a]
        group = [((x+t-v) % n)//h for x,v in zip(a,e)]
        assert group.count(0) == group.count(1) == h
        wraps = baseline = actual = 0
        for i in range(n):
            for j in range(n):
                if i == j or group[i] != group[j]:
                    continue
                gap = (j-i) % n
                wrap = not 0 < gap + e[j] - e[i] < n
                wraps += wrap
                observed = ((p[i]-p[j])%n-gap)**2
                initial = (n-2*gap)**2
                assert observed >= initial-2*n*abs(e[i]-e[j])-n*n*wrap
                baseline += initial
                actual += observed
        total = sum(map(abs,e))
        assert wraps <= 2*total
        assert 6*baseline >= n*n*(n*n+2)-6*n**3
        assert 2*n*n*gamma >= actual
        assert gamma >= Fraction(n*n+2,12)-Fraction(n,2)-Fraction(2*(n-1),n)*total
    return 1


def verify():
    total = half = 0
    for n in range(3,9):
        for p in permutations(range(n)):
            half += control(p,True)
            total += 1
    print('Labeled controls',total,'with antipodally repeating differences',half,flush=True)
    rng = Random(431)
    larger = 0
    for k, multiplier in ((5,2),(8,5),(12,7),(15,4)):
        for width in range(2,6):
            for _ in range(4):
                base = list(range(width))
                rng.shuffle(base)
                lag = [rng.randrange(k) for j in base]
                p = [base[i%width]+width*((lag[i%width]+multiplier*(i//width))%k)
                     for i in range(k*width)]
                assert sorted(p) == list(range(len(p)))
                control(p)
                larger += 1
    print('Larger labeled equivariant controls',larger,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    cutoffs()
    interval_thresholds()
    verify()
