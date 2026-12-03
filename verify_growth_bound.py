"""Verify the four-mark theorem and the full fourth adjacent-deficit layer.

Run with Python 3.9+ from any directory, without optimization. The two
compressed files store literal words, with signed one-based window starts.
Each line is MODE, size, offset, base-36 relative permutation, and the word.
B requires both insertion directions in every gap, R a bounded right
overrun, and P certifies only the stated finite physical permutation.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations
from pathlib import Path
import gzip

from wrapped4_growth import supported_gaps

HERE = Path(__file__).resolve().parent
DIGITS = "0123456789abcdefghijklmnopqrstuvwxyz"


def cap(n):
    return (n*n//4 + 4)//3


def signature(sigma):
    n = len(sigma)
    sites = [i for i, v in enumerate(sigma) if i != v]
    if not sites:
        return (), ()
    index = {site: i for i, site in enumerate(sites)}
    ordinal = tuple(index[sigma[site]] for site in sites)
    gaps = tuple((sites[(i+1) % len(sites)]-site-1) % n
                 for i, site in enumerate(sites))
    return ordinal, gaps


def read_certificates(name):
    with gzip.open(HERE / name, "rt") as file:
        for number, line in enumerate(file, 1):
            mode, size, offset, symbols, *letters = line.split()
            n, b = int(size), int(offset)
            sigma = tuple(DIGITS.index(v) for v in symbols)
            word = tuple(map(int, letters))
            assert mode in ("P", "R", "B") and 0 <= b < n
            assert sorted(sigma) == list(range(n)) and len(word) <= cap(n), number
            source = [(v+b) % n for v in sigma]
            state = source[:]
            for move in word:
                assert 1 <= abs(move) <= n, number
                i = abs(move)-1
                j, k, l = (i+1) % n, (i+2) % n, (i+3) % n
                if move > 0:
                    state[i], state[j], state[k], state[l] = state[j], state[k], state[l], state[i]
                else:
                    state[i], state[j], state[k], state[l] = state[l], state[i], state[j], state[k]
            assert state == list(range(n)), (name, number, "physical endpoint")
            if mode != "P":
                overrun = (n+3-2*b)//4 if mode == "R" else 0
                assert overrun >= 0
                gaps = supported_gaps(source, b, word, overrun)
                assert all(right and (mode == "R" or left) for right, left in gaps), (
                    name, number, "insertion directions")
            yield mode, n, b, *signature(sigma), len(word)


def rotate(seq, k):
    return seq[k:] + seq[:k]


@cache
def ordinal_form(t):
    """Least cyclic conjugate and all origins that realize it."""
    if not t:
        return (), (0,)
    m = len(t)
    conjugates = [tuple((v-k) % m for v in rotate(t,k)) for k in range(m)]
    smallest = min(conjugates)
    return smallest, tuple(k for k, form in enumerate(conjugates) if form == smallest)


def gap_forms(t, gaps):
    """Keep all remaining origins after normalizing ordinal and gap residues."""
    ordinal, shifts = ordinal_form(t)
    layouts = [rotate(gaps,k) for k in shifts]
    residues = [tuple(g % 3 for g in layout) for layout in layouts]
    smallest = min(residues)
    return (ordinal, smallest), [g for g,r in zip(layouts,residues) if r == smallest]


def cyclic_class(t, gaps):
    ordinal, shifts = ordinal_form(t)
    return ordinal, min(rotate(gaps,k) for k in shifts)


def central(n):
    return tuple(min(range(r,n,3), key=lambda b: (abs(n-2*b),b)) for r in range(3))


@cache
def gap_tuples(n, m, reduced):
    def extend(slots, total, retained):
        if slots == 0:
            if total == 0:
                yield ()
            return
        for first in range(total+1):
            triples = retained + first//3
            if reduced and triples > 1:
                break
            for rest in extend(slots-1, total-first, triples):
                yield (first,)+rest
    return tuple(extend(m,n-m,0))


@cache
def ordinals(m):
    results = []
    for t in permutations(range(m)):
        if any(i == v for i,v in enumerate(t)) or ordinal_form(t)[0] != t:
            continue
        area = sum(max(0,v-i) for i,v in enumerate(t))
        nested = sum((t[i]>i) == (t[j]>j) and t[i]>t[j]
                     for j in range(m) for i in range(j))
        results.append((t,area-nested))
    return tuple(results)


def small_classes(n):
    yield (), ()
    for m in range(2,5):
        for t, _ in ordinals(m):
            shifts = ordinal_form(t)[1]
            for gaps in gap_tuples(n,m,False):
                if gaps == min(rotate(gaps,k) for k in shifts):
                    yield t, gaps


def verify_four_marks():
    actual = set()
    for mode,n,b,t,gaps,_ in read_certificates("four_mark_certificates.txt.gz"):
        assert len(t) <= 4
        row = mode,n,b,cyclic_class(t,gaps)
        assert row not in actual
        actual.add(row)
    expected = set()
    for n in range(11,22):
        for shape in small_classes(n):
            for b in (0,1):
                expected.add(("P",n,b,shape))
            if n <= 16:
                for b in central(n):
                    expected.add(("B",n,b,shape))
                for b in range(2,min(central(n))):
                    expected.add(("R",n,b,shape))
    assert actual == expected, (len(actual-expected),len(expected-actual))
    print("Four-mark certificates:", dict(Counter(k[0] for k in expected)), flush=True)


@cache
def ordinal_symmetries(t):
    m = len(t)
    inverse = tuple(t.index(i) for i in range(m))
    reflected = tuple(-t[-i % m] % m for i in range(m))
    inverse_reflected = tuple(-inverse[-i % m] % m for i in range(m))
    return t, inverse, reflected, inverse_reflected


def orientations(t, gaps, n, b):
    reverse = gaps[::-1]
    return zip(ordinal_symmetries(t), (gaps,gaps,reverse,reverse), (b,n-b,n-b,b))


class GrowthTable:
    def __init__(self):
        self.words = defaultdict(set)
        self.finite = set()

    def register(self, mode, n, b, t, gaps, length):
        for shape, layout, offset in orientations(t,gaps,n,b):
            if mode == "P":
                self.finite.add((n,offset,cyclic_class(shape,layout)))
            else:
                assert mode == "B"
                form, choices = gap_forms(shape,layout)
                a = n-offset
                self.words[form,offset%3].add((a,offset,min(choices),3*length-a*offset))

    def covers(self, t, gaps, n, b):
        form, choices = gap_forms(t,gaps)
        a = n-b
        margin = 3*cap(n)-a*b
        for a0,b0,base,charge in self.words.get((form,b%3), ()):
            if a0 > a or b0 > b or (a-a0) % 3 or charge > margin:
                continue
            if any(all(g0 <= g for g0,g in zip(base,layout)) for layout in choices):
                return True
        return False


def verify_frontier():
    table = GrowthTable()
    modes = Counter()
    for mode,n,b,t,gaps,length in read_certificates("deficit_four_certificates.txt.gz"):
        assert 5 <= len(t) <= 8
        table.register(mode,n,b,t,gaps,length)
        modes[mode] += 1
    print("Higher-support certificates:", dict(modes), flush=True)
    cases = exceptions = children = smaller = 0
    for n in range(11,28):
        subtotal = 0
        for m in range(2,9):
            for t,q in ordinals(m):
                offsets = [b for b in range(1,n) if n*n//4-b*(n-b)+q <= 4]
                if not offsets:
                    continue
                shifts = ordinal_form(t)[1]
                for g in gap_tuples(n,m,n >= 17):
                    if any(rotate(g,s) < g for s in shifts):
                        continue
                    for b in offsets:
                        subtotal += 1
                        if m <= 4:
                            smaller += 1   # Covered for every offset by the four-mark theorem.
                            continue
                        if table.covers(t,g,n,b):
                            continue
                        assert (n,b,cyclic_class(t,g)) in table.finite, (n,b,t,g)
                        exceptions += 1
                        for i,j in combinations_with_replacement(range(m),2):
                            next_gaps = list(g)
                            next_gaps[i] += 3
                            next_gaps[j] += 3
                            assert table.covers(t,tuple(next_gaps),n+6,b+3), (n,b,t,g,i,j)
                            children += 1
        cases += subtotal
        print(f"n={n}: {subtotal:,} base cases", flush=True)
    assert cases == 516635 and smaller == 10759
    print(f"Verified {cases:,} base cases, {exceptions:,} physical exceptions, "
          f"and {children:,} second-stage checks.", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so certificate assertions are enabled.")
    verify_four_marks()
    verify_frontier()
