"""Select a minimum adjacent-swap lift from prescribed outgoing residues."""

from itertools import combinations, permutations, product
from random import Random

from wrapped4_general import outgoing_counts


def relative_data(p, b):
    n = len(p)
    targets = [(v-b) % n for v in p]
    sites = [i for i in range(n) if targets[i] != i]
    rank = {v:j for j,v in enumerate(sites)}
    s = len(sites)
    compact = [j+(rank[targets[i]]-j) % s for j,i in enumerate(sites)]
    winding = sum(v-i for i,v in enumerate(compact))//s if s else 0
    return targets, sites, compact, b+winding-s


def materialize(targets, b, lower):
    n = len(targets)
    return [i + ((v-i) % n) + b - n + (n if v == i and i not in lower else 0)
            for i,v in enumerate(targets)]


def select_lift(p, b, modulus=3, residues=None, reserve=None):
    """Prescribe residues on the moved sites of p-b, in increasing site order.

    Each reserve entry gives a minimum lower prefix and upper suffix of the
    corresponding fixed gap. Fixed rows have counts zero or b.
    """
    n = len(p)
    if not (0 <= b < n and modulus >= 1 and sorted(p) == list(range(n))):
        raise ValueError("Expected a permutation, a rotation in range and a positive modulus.")
    targets, sites, compact, lower_count = relative_data(p, b)
    s = len(sites)
    if residues is None:
        residues = [0]*s
    if len(residues) != s:
        raise ValueError("Give one residue for each moved relative site in circular order.")
    if not 0 <= lower_count <= n-s:
        return None
    if not s:
        return materialize(targets, b, set(range(b)))

    intrinsic = outgoing_counts(compact)
    component = [-1]*s
    base = [0]*s
    cycles = 0
    for start in range(s):
        if component[start] != -1:
            continue
        i = start
        while component[i] == -1:
            component[i] = cycles
            j = compact[i] % s
            wanted = (base[i]+residues[i]-intrinsic[i]-(compact[i]//s)*lower_count) % modulus
            if j == start:
                if wanted:
                    return None
            else:
                base[j] = wanted
            i = j
        cycles += 1

    gaps = [(sites[(j+1) % s]-v-1) % n for j,v in enumerate(sites)]
    if reserve is None:
        reserve = [(0,0)]*s
    if len(reserve) != s or any(min(lo,hi) < 0 for lo,hi in reserve):
        raise ValueError("Expected nonnegative lower and upper reserves for each gap.")
    for shifts in product(range(modulus), repeat=cycles-1):
        offsets = (0, *shifts)
        prefix = [(x+offsets[c]) % modulus for x,c in zip(base,component)] + [lower_count]
        needed = [lo+(prefix[j+1]-prefix[j]-lo) % modulus
                  for j,(lo,_) in enumerate(reserve)]
        largest = [g-hi for g,(_,hi) in zip(gaps,reserve)]
        if any(x>g for x,g in zip(needed,largest)):
            continue
        remaining = lower_count-sum(needed)
        room = [(g-x)//modulus for x,g in zip(needed,largest)]
        if not 0 <= remaining <= modulus*sum(room):
            continue
        assert remaining % modulus == 0
        lower = set()
        for i, count, blocks in zip(sites, needed, room):
            add = min(remaining, modulus*blocks)
            remaining -= add
            lower.update((i+j+1) % n for j in range(count+add))
        assert remaining == 0
        return materialize(targets, b, lower)
    return None


def compatible_minimum(p):
    """Find a three-divisible minimum lift if one exists at any rotation."""
    for b in range(0, len(p), 3):
        result = select_lift(p, b)
        if result is not None:
            return result
    return None


def verify():
    small = larger = 0
    rng = Random(253187)
    for n in range(2, 8):
        for p in permutations(range(n)):
            possible = False
            for b in range(n):
                relative, sites, _, lower = relative_data(p,b)
                fixed = [i for i,v in enumerate(relative) if v == i]
                brute = set()
                if 0 <= lower <= len(fixed):
                    for subset in combinations(fixed,lower):
                        c = outgoing_counts(materialize(relative,b,set(subset)))
                        brute.add(tuple(c[i] % 3 for i in sites))
                        possible |= all(x % 3 == 0 for x in c)
                requests = brute | {(0,)*len(sites), tuple(rng.randrange(3) for _ in sites)}
                for v in requests:
                    w = select_lift(p,b,residues=v)
                    assert (w is not None) == (v in brute)
                    if w is not None:
                        c = outgoing_counts(w)
                        assert tuple(c[i] % 3 for i in sites) == v
                        assert [i % n for i in w] == list(p) and sum(w) == sum(range(n))
                small += 1
            assert (compatible_minimum(p) is not None) == possible
    for _ in range(600):
        n = rng.randrange(16, 100)
        b = rng.randrange(n//3, 2*n//3)
        changed = sorted(rng.sample(range(n), rng.randrange(2, min(15,n//3)+1)))
        shuffled = changed[:]
        rng.shuffle(shuffled)
        p = [(i+b) % n for i in range(n)]
        for i,j in zip(changed,shuffled):
            p[i] = (j+b) % n
        rel,sites,_,lower = relative_data(p,b)
        fixed = [i for i,v in enumerate(rel) if v == i]
        d = rng.randrange(2, 8)
        c = outgoing_counts(materialize(rel,b,set(rng.sample(fixed,lower))))
        v = [c[i] % d for i in sites]
        w = select_lift(p,b,d,v)
        assert w is not None and [x % n for x in w] == p and sum(w) == sum(range(n))
        checked = outgoing_counts(w)
        assert [checked[i] % d for i in sites] == v
        larger += 1
    print(f"Cross-checked {small} small permutation/rotation pairs and "
          f"{larger} larger prescribed-residue lifts.")


if __name__ == "__main__":
    verify()
