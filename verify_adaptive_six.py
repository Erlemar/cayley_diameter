"""Certify that some consecutive six target labels can be placed within n-3 moves.

Generate the finite centered projections first with "linear_packet --central DIR".
Run this verifier with DIR. The proof covers all n >= 15 and leaves the
unmarked labels in arbitrary order.
"""
from collections import defaultdict, deque
from itertools import accumulate
from pathlib import Path
import sys


def pattern(positions, n):
    order = tuple(sorted(range(6), key=positions.__getitem__))
    sites = [-1, *(positions[i] for i in order), n]
    gaps = tuple(b-a-1 for a, b in zip(sites, sites[1:]))
    return order, gaps


def unpack(order, gaps):
    cells = list(accumulate(a+1 for a in gaps[:6]))
    positions = [0]*6
    for label, site in zip(order, cells):
        positions[label] = site-1
    return tuple(positions)


def signed(i, n):
    return i if i < n//2 else i-n


def centered_data(directory, n):
    result = {}
    for line in (directory / f"six_center_{n}.txt").read_text().splitlines():
        *positions, length = map(int, line.split())
        assert len(set(positions)) == len(positions) == 6
        assert all(0 <= v < n for v in positions)
        assert n-3 < length <= n
        p = pattern(positions, n)
        assert p not in result
        result[p] = length-n
    return result


def grow(previous):
    """Invert the deterministic removal of the leftmost and rightmost blank triples."""
    following = {}
    for (order, gaps), excess in previous.items():
        usable = [j for j, g in enumerate(gaps) if g >= 3]
        left = usable[0] if usable else 6
        right = usable[-1] if usable else 0
        for i in range(left+1):
            for j in range(max(i, right), min(6, i+excess+2)+1):
                parent = list(gaps)
                parent[i] += 3
                parent[j] += 3
                p = order, tuple(parent)
                assert p not in following
                following[p] = excess-(j-i)
    return following


def normalized(high, n):
    return {tuple(signed(v, n) for v in unpack(*p)): cost for p, cost in high.items()}


def check_word(n, positions, prefix, seam, word):
    """Check the base word and the hypotheses for enlarging its central blank gap."""
    z = list(positions)
    if prefix:
        k = signed(abs(prefix)-1, n)
        assert 1 <= abs(prefix) <= n
        assert max(*z, k+3)-min(*z, k) < n
        step = 1 if prefix > 0 else -1
        z = [k+(v-k-step) % 4 if k <= v < k+4 else v for v in z]
    delta = [v-seam for v in z]
    assert all(-n < d < n for d in delta)
    low = [d for d in delta if d >= 0]
    high = [n+d for d in delta if d < 0]
    assert max([-1, *low]) < min([n, *high])
    cells = [d % n for d in delta]
    for move in word:
        k = abs(move)-1
        assert 0 <= k <= n-4
        sign = 1 if move > 0 else -1
        cells = [k+(v-k-sign) % 4 if k <= v < k+4 else v for v in cells]
    target = (n-6)//2-seam
    assert cells == list(range(target, target+6))
    assert len(word)+bool(prefix) <= n-3


def certified_exceptions():
    result = defaultdict(set)
    path = Path(__file__).with_name("six_window_words.txt")
    for row in path.read_text().splitlines():
        n, *v = map(int, row.split())
        positions = tuple(v[:6])
        prefix, seam, *word = v[6:]
        assert positions not in result[n]
        check_word(n, positions, prefix, seam, word)
        result[n].add(positions)
    return result


def verify_acyclic(placements, n):
    """Each step advances the first target label and the reference chart one site."""
    successors = defaultdict(set)
    indegree = defaultdict(int)
    for t in placements:
        u = t[:5]
        v = tuple((x-1) % n for x in t[1:])
        if v not in successors[u]:
            successors[u].add(v)
            indegree[v] += 1
    nodes = set(successors) | set(indegree)
    front = deque(u for u in nodes if indegree[u] == 0)
    count = 0
    while front:
        u = front.popleft()
        count += 1
        for v in successors[u]:
            indegree[v] -= 1
            if not indegree[v]:
                front.append(v)
    assert count == len(nodes), f"A closed walk survives at {n} sites"


def verify(directory):
    words = certified_exceptions()
    retained = {}
    stable = {}
    for n in range(15, 72):
        high = centered_data(directory, n) if n <= 23 else grow(retained[n-6])
        norm = normalized(high, n)
        base = n if n <= 23 else 18+(n-18) % 6
        extra = words[base]
        rest = [tuple(v % n for v in t) for t in norm if t not in extra]
        verify_acyclic(rest, n)
        if 60 <= n < 66:
            # Once all coordinates have magnitude at most 14, a further inflation
            # moves them by at most six. Only the central blank gap grows with n.
            assert all(abs(v) <= 14 for t in norm for v in t)
            assert n-2*14-1 >= 6 and n//2 > 14+6
            stable[n % 6] = norm
        if n >= 66:
            assert norm == stable[n % 6]
            print(f"Residue {n%6}: {len(norm):,} recurrent placements, acyclic after local words.")
        retained[n] = high
        retained.pop(n-6, None)
    print(f"Checked {sum(map(len, words.values()))} literal words and all six uniform transitions.")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Run with assertions enabled: python3 verify_adaptive_six.py DIRECTORY")
    verify(Path(sys.argv[1]))
