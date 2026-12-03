"""Bound the adjacent-distance deficit from any known displacement counts."""

from itertools import permutations
from random import Random

from verify_displacement_histogram import counts, twice_defect_bound
from verify_guarded_charts import defect


def close_pairs(population, parts):
    size, extra = divmod(population, parts)
    return parts*size*(size-1)//2 + extra*size


def cluster_bound(n, frequencies, offset):
    """Return an integer lower bound on intrinsic defect using partial frequencies."""
    entries = sorted(((s-offset) % n, m) for s, m in frequencies.items()
                     if m and s != offset)
    mass, moment = [0], [0]
    for r, count in entries:
        mass.append(mass[-1]+count)
        moment.append(moment[-1]+count*r)
    best = [0]*(len(entries)+1)
    for first, (lo, _) in enumerate(entries):
        median = first
        for last in range(first, len(entries)):
            hi = entries[last][0]
            end = last+1
            total = mass[end]-mass[first]
            while 2*(mass[median+1]-mass[first]) < total:
                median += 1
            center = entries[median][0]
            deviation = (center*(mass[median]-mass[first])-moment[median]+moment[first]
                         +moment[end]-moment[median]-center*(mass[end]-mass[median]))
            # Ceil((n-lo)/lo) positive pieces and ceil(hi/(n-hi)) negative pieces.
            pieces = (n-1)//lo + (n-1)//(n-hi)
            reward = max(0, close_pairs(total, pieces)-deviation)
            best[end] = max(best[end], best[first]+reward)
    return (mass[-1]+1)//2 + best[-1]


def example(n, separation, amount, radius):
    frequencies = {n//2+sign*separation+d: amount
                   for sign in (-1, 1) for d in range(-radius, radius+1)}
    assert len(frequencies)==2*(2*radius+1) and sum(frequencies.values())<=n
    def bounds(b):
        loss = n*n//4-b*(n-b)
        return (loss+cluster_bound(n,frequencies,b),
                loss+(twice_defect_bound(n,frequencies,b)+1)//2)
    return tuple(map(min,zip(*(bounds(b) for b in range(n)))))


def test():
    rng = Random(903712)
    checked = 0
    for n in range(2,9):
        for p in permutations(range(n)):
            f = counts(p)
            assert (twice_defect_bound(n,f,0)+1)//2 <= cluster_bound(n,f,0) <= defect(p)
            checked += 1
    for _ in range(800):
        n = rng.randrange(12,85)
        p = list(range(n))
        rng.shuffle(p)
        b = rng.randrange(n)
        f = counts(p)
        lower = {s:rng.randrange(v+1) for s,v in f.items()}
        assert cluster_bound(n,lower,b) <= defect([(v-b)%n for v in p])
        checked += 1
    print(f"Verified {checked:,} full and partial histograms.")
    assert example(1000,27,66,2)==(1892,614)
    shifts = (*range(471,476),*range(525,530))
    witness = [(i+shifts[i%10])%1000 for i in range(1000)]
    assert len(set(witness)) == 1000 and set(counts(witness).values()) == {100}
    assert (9*(250000-1892)+16204)//27 == 83302
    print("Two five-value clusters at 1,000 sites give a radius bound of 83,302.")


if __name__ == "__main__":
    test()
