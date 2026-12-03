"""Check rotations advancing by a fixed number of ranks across triple-sized gaps."""
from pathlib import Path
from random import Random

from wrapped4_bridge import apply_affine
from wrapped4_general import outgoing_counts, shifted
from wrapped4_growth import inflate_word, inflated_permutation, supported_gaps
from wrapped4_paired_blocks import replay
from wrapped4_residue_lifts import materialize
from wrapped4_runs import rectangle
from wrapped4_wide_packets import sweep


def layout(gaps, step):
    sites = []
    n = 0
    for gap in gaps:
        sites.append(n)
        n += gap+1
    order = list(range(n))
    for j, i in enumerate(sites):
        order[i] = sites[(j+step) % len(sites)]
    return order, sites


def packet_word(gaps, step, lower_quota):
    relative, sites = layout(gaps, step)
    n, m = len(relative), len(sites)
    b = m-step+lower_quota
    fixed = [i for i, v in enumerate(relative) if i == v]
    if not 0 <= lower_quota <= len(fixed):
        raise ValueError("The lower quota must fit the fixed sites.")
    lower = set(fixed[:lower_quota])
    lift = materialize(relative, b, lower)
    upper_groups = {}
    for i, gap in zip(sites, gaps):
        assert gap % 3 == 0
        for start in range(i+1, i+gap+1, 3):
            upper = [j for j in range(start, start+3) if j not in lower]
            if upper:
                upper_groups[upper[0]] = len(upper)
    prefix = []
    if lower_quota >= 3:
        cut = fixed[0]
    else:
        partial = next((j for j, site in enumerate(sites) if site+1 in lower), -1)
        j = (partial+1) % m
        cut = sites[j]
        g0, g1 = gaps[j], gaps[(j+1) % m]
        for crossed, start in ((g0, cut+1), (g0+g1, cut+2)):
            if crossed:
                prefix.extend(shifted(rectangle(crossed, 1, 0), start, n))
    after = apply_affine(lift, prefix)
    code = outgoing_counts(after)
    assert all(code[(cut+j) % n] == 0 for j in range(3))
    old_sites = [v % n for v in apply_affine(list(range(n)), prefix)]
    position = {old: i for i, old in enumerate(old_sites)}
    groups = {position[old]: width for old, width in upper_groups.items()}
    for old, width in upper_groups.items():
        assert all(old_sites[(position[old]+j) % n] == old+j for j in range(width))
    word = prefix+sweep(code, groups, cut, 3, 0)
    assert apply_affine(lift, word) == list(range(n))
    excess = 3*len(word)-b*(n-b)+step*(m-step)
    assert excess <= (14*(step+1) if lower_quota % 3 else 0)
    return word


def seeds():
    bank = {}
    for row in Path(__file__).with_name('rank_shift_triple_gaps.txt').read_text().splitlines():
        m, k, r, *word = map(int, row.split())
        n, b = m+3, m-k+r
        relative, _ = layout([0]*(m-1)+[3], k)
        p = [(v+b) % n for v in relative]
        assert replay(p, word, True) == list(range(n))
        assert 3*len(word) <= b*(n-b)+4
        cuts = supported_gaps(p, b, word)
        assert all(right and left for right, left in cuts)
        assert (m, k, r) not in bank
        bank[m, k, r] = p, b, word, cuts
    assert set(bank) == {(m, k, r) for m in range(7, 29)
                         for k in range(1, m//2+1) for r in (1, 2)}
    return bank


def verify():
    bank = seeds()
    rng = Random(21112026)
    for _ in range(35):
        p, b, old, cuts = rng.choice(list(bank.values()))
        packets = []
        for sign in (-1, 1, rng.choice((-1, 1))):
            pair = rng.choice(cuts)
            packets.append((rng.choice(pair[sign < 0]), sign))
        word = inflate_word(len(p), b, old, packets)
        new = inflated_permutation(p, b, packets)
        assert replay(new, word, True) == list(range(len(new)))
        width = b+3*sum(sign < 0 for _, sign in packets)
        assert 3*len(word) <= width*(len(new)-width)+4
    cases = 0
    for m in (7, 12, 28, 29, 31, 42):
        for _ in range(6):
            gaps = [3*rng.choice((0, 0, 0, 1, 2)) for j in range(m)]
            k = rng.randint(1, m//2)
            for lower in {*range(min(3, sum(gaps))+1), sum(gaps), rng.randint(0, sum(gaps))}:
                packet_word(gaps, k, lower)
                cases += 1
    print('Verified', len(bank), 'growing roots, 35 enlarged words and', cases, 'full packet paths.')


if __name__ == '__main__':
    verify()
