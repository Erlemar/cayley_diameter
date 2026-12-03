"""Check the fixed-site interval argument in the unrestricted wrapped-four bound."""

from itertools import permutations
from random import Random

from verify_chained_comparisons import chains, realized
from verify_guarded_charts import defect
from verify_reciprocal_comparisons import generated
from verify_transparent_openings import extra_tests


def clipped_quota(p, gaps, old, extra, quota):
    fixed = sorted(v for gap in gaps for v in gap)
    count = len(fixed)
    if not count:
        return 0, 0
    width = 2*min(quota, count-quota)
    extras = [candidate for candidate, _ in extra]
    starts = {v: 0 for v in fixed}
    for group, weight in ((old, 2), (extras, 1)):
        for item in group:
            starts[item.first] += weight
    circle = fixed+fixed
    sums = [0]
    for v in circle:
        sums.append(sums[-1]+starts[v])
    first = max(range(count), key=lambda i: sums[i+width]-sums[i])
    weight = sums[first+width]-sums[first]
    assert weight*count >= width*(2*len(old)+len(extras))
    arc = set(circle[first:first+width])
    allowed = {i for i, gap in enumerate(gaps) if all(v in arc for v in gap)}
    kept = [[c for c in group if all(i in allowed for i in c.gaps)] for group in (old, extras)]
    lost_to_ends = weight-2*len(kept[0])-len(kept[1])
    assert 0 <= lost_to_ends <= 32

    used = set(i for group in kept for c in group for i in c.gaps)
    constrained = {v for i in used for v in gaps[i]}
    initial = {v for i in used if i % 2 for v in gaps[i]}
    half = len(constrained)//2
    for v in sorted(constrained):
        if len(initial) == half:
            break
        initial.symmetric_difference_update([v])
    assert len(initial) == half
    free = sorted(set(fixed)-constrained)
    best = 0
    for side in (initial, constrained-initial):
        assert 0 <= quota-len(side) <= len(free)
        chosen = side | set(free[:quota-len(side)])
        assert len(chosen) == quota
        broken = sum((a in chosen) != (b in chosen) for gap in gaps for a, b in zip(gap, gap[1:]))
        # Only gaps containing a linear end, the balancing cut or the free-site cut can split.
        assert broken <= 4
        best = max(best, realized(p, kept[0]+kept[1], chosen))
    coloring_loss = 2*len(kept[0])+len(kept[1])-2*best
    assert coloring_loss <= 32
    return lost_to_ends, max(coloring_loss, 0)


def inspect(p, rng, check_quota):
    q = defect(p)
    if not q:
        return 0, 0, 0
    n = len(p)
    h = z = bad = d = incidences = 0
    old_total = ext_total = stops = 0
    clip = color = 0
    for side in (p, [n-1-v for v in reversed(p)]):
        gaps, old, h, z, bad = chains(side)
        extra, local_stops, incidences = extra_tests(side)
        old_total += len(old)
        ext_total += len(extra)
        stops += local_stops
        d = sum(max(0, len(gap)-1) for gap in gaps)
        fixed = sum(map(len, gaps))
        if check_quota:
            a, b = clipped_quota(side, gaps, old, extra, rng.randrange(fixed+1))
            clip, color = max(a, clip), max(b, color)
    y, v = d-bad, 2*h-stops
    twice_k = 2*n-6*q-3*d
    assert ext_total >= stops-2*incidences-y
    assert 2*old_total+ext_total >= 2*twice_k+y+8*z+v+2*h
    assert fixed-h-twice_k == 4*q+3*d+2*z-n >= 0
    return clip, color, ext_total


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    rng = Random(460)
    cases = checked = opportunities = max_clip = max_color = 0
    for family in (permutations(range(8)), (generated(rng) for _ in range(2500))):
        for p in family:
            test = len(p) != 8 or cases % 7 == 0
            a, b, e = inspect(p, rng, test)
            cases += 1
            checked += test
            opportunities += e
            max_clip, max_color = max(max_clip, a), max(max_color, b)
    print(f'{cases:,} diagrams, {opportunities:,} one-band opportunities, '
          f'{checked:,} exact quota tests. Maximum observed endpoint and color losses '
          f'in half-comparison units were {max_clip} and {max_color}.')
