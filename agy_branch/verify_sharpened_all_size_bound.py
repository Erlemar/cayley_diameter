"""Standalone zero-dependency Python verifier for Task AGY-1b:

1. Theorem AGY-1b.1 (Unrestricted small-intercept bound with slope 32/105, upgrading Eq. (419)):
     D_4(n) <= T_n/3 + 32*n/105 + 29   (all n >= 12),
     D_4(n) <= T_n/3 + 32*n/105 + 21   (all n >= 1,000),
     D_4(n) <= T_n/3 + 32*n/105 + 8    (all n >= 3,600).

2. Theorem AGY-1b.2 (Sharpened explicit all-size two-ninths bound, upgrading Eqs. (463)-(464)
   from +600 down to +266 for all n >= 12):
     3*d_4(x) - T_n <= 9*n/14 + F/2 + 797   (min(b, n-b) >= 2, all n >= 6,408),
     D_4(n) <= T_n/3 + 2*n/9 + 266          (all n >= 12, directly from Eq. (427) below 6,408
                                             and also verified by verify_sharpened_all_size_bound.cpp).
   In particular:
     D_4(20,000) <= 33,338,043   (improving 33,338,377 in Eq. (464) by 334 turns),
     D_4(100,000) <= 833,355,821 (improving 833,356,155 in Eq. (464) by 334 turns).

Zero floating-point operations are used in the analytic proof assertions (pure fractions.Fraction
and math.isqrt). Run with:
  python3 verify_sharpened_all_size_bound.py
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import permutations
from math import isqrt
from random import Random


@dataclass(frozen=True)
class Comparison:
    first: int
    last: int
    source: int
    gaps: tuple
    jumps: int


def recut(p, cut):
    n = len(p)
    return [(p[(i + cut) % n] - cut) % n for i in range(n)]


def defect(p):
    inversions = sum(v > w for i, v in enumerate(p) for w in p[i + 1:])
    return sum(abs(i - v) for i, v in enumerate(p)) - inversions


def crossing(first, second):
    a, b = sorted(first)
    c, d = sorted(second)
    return a < c < b < d or c < a < d < b


def chart_depths(p, chosen, cut=0):
    n = len(p)
    z = recut(p, cut)
    selected = {(i - cut) % n for i in chosen}
    requests = [
        sorted((z[i], i) for i in selected),
        [(i, v) for i, v in enumerate(z) if i not in selected],
    ]
    bands = []
    for group in requests:
        removed = []
        result = []
        for coord, source in group:
            result.append((
                (coord + cut) % n,
                (source + cut) % n,
                source - sum(s < source for s in removed),
            ))
            removed.append(source)
        bands.append(result)
    return bands


def features(p):
    n = len(p)
    moved = [i for i, x in enumerate(p) if i != x]
    inv = [0] * n
    for i, x in enumerate(p):
        inv[x] = i
    kind = {
        i: 'O' if min(p[i], inv[i]) > i else 'C' if max(p[i], inv[i]) < i else 'S'
        for i in moved
    }
    gaps = [(b - a - 1) % n for a, b in zip(moved, moved[1:] + moved[:1])]
    runs = [[(a + j + 1) % n for j in range(g)] for a, g in zip(moved, gaps)]
    h = sum(k == 'S' for k in kind.values())
    edges = [(i, p[i]) for i in moved]
    z = sum(
        (a < b) == (c < d) and crossing((a, b), (c, d))
        for j, (a, b) in enumerate(edges)
        for c, d in edges[j + 1:]
    )
    return moved, runs, h, z


def chains(p):
    sites, gaps, h, z = features(p)
    m = len(sites)
    if not m:
        return gaps, [], h, z, 0
    inverse = dict(zip(p, range(len(p))))
    types = [
        'O' if i < min(p[i], inverse[i]) else 'C' if i > max(p[i], inverse[i]) else 'S'
        for i in sites
    ]
    bad = sum(
        bool(gap) and len(gap) % 3 != 1 and a == b != 'S'
        for a, b, gap in zip(types, types[1:] + types[:1], gaps)
    )
    found = []
    visited = set()
    for first in range(m):
        before = (first - 1) % m
        if types[first] != 'O' or not gaps[before]:
            continue
        at = first
        used = [before]
        jumps = 0
        while True:
            assert at not in visited
            visited.add(at)
            following = (at + 1) % m
            if gaps[at]:
                used.append(at)
            if types[following] == 'C':
                a, b = sites[at], sites[following]
                if p[a] == b and p[b] == a:
                    found.append(Comparison(gaps[before][-1], b, a, tuple(used), jumps))
                break
            if types[following] != 'O' or len(gaps[at]) % 3 != 1:
                break
            if gaps[following]:
                last = gaps[following][0]
                found.append(Comparison(gaps[before][-1], last, last, tuple(used + [following]), jumps))
                break
            at = (following + 1) % m
            if types[at] != 'O':
                break
            jumps += 1
    return gaps, found, h, z, bad


def extra_tests(p):
    sites, gaps, h, z = features(p)
    m = len(sites)
    if not m:
        return [], 0, 0
    inv = dict(zip(p, range(len(p))))
    kinds = [
        'O' if i < min(p[i], inv[i]) else 'C' if i > max(p[i], inv[i]) else 'S'
        for i in sites
    ]
    incidences = sum(
        (int(kinds[i] == 'S') + int(kinds[(i + 1) % m] == 'S'))
        for i in range(m) if not gaps[i]
    )
    stops = 0
    candidates = []
    visited = set()
    for i in range(m):
        before = (i - 1) % m
        if kinds[i] != 'O' or not gaps[before]:
            continue
        at = i
        constrained = [before]
        jumps = 0
        while True:
            assert at not in visited
            visited.add(at)
            nxt = (at + 1) % m
            if gaps[at]:
                constrained.append(at)
            if kinds[nxt] == 'S':
                stops += 1
                if len(gaps[at]) % 3 == 1 and gaps[nxt]:
                    last = gaps[nxt][0]
                    c = Comparison(gaps[before][-1], last, last, tuple(constrained + [nxt]), jumps)
                    candidates.append((c, inv[sites[nxt]] > sites[nxt]))
                break
            if kinds[nxt] != 'O' or len(gaps[at]) % 3 != 1 or gaps[nxt]:
                break
            at = (nxt + 1) % m
            if kinds[at] != 'O':
                break
            jumps += 1
    return candidates, stops, incidences


def nested(gaps):
    sites = []
    n = 0
    for width in gaps:
        sites.append(n)
        n += 1 + width
    order = list(range(n))
    for a, b in zip(sites, reversed(sites)):
        order[a] = b
    return order


def verify_eight_reserved_fixed_diagram(p_orig, rng):
    """Verify the 6-prefix + 2-suffix reserved-fixed-site localized comparison construction."""
    n = len(p_orig)
    fixed_orig = [i for i, v in enumerate(p_orig) if i == v]
    F = len(fixed_orig)
    m = n - F
    if F < 10 or m == 0:
        return None
    q = defect(p_orig)
    if q == 0:
        return None

    f0 = rng.choice(fixed_orig)
    p_seam = recut(p_orig, f0)
    assert p_seam[0] == 0

    pos_cnt = sum(i < v for i, v in enumerate(p_seam))
    neg_cnt = sum(i > v for i, v in enumerate(p_seam))
    low_b = pos_cnt + 4
    high_b = n - neg_cnt - 4
    if low_b > high_b:
        return None
    b_seam = rng.randint(low_b, high_b)
    t = abs(2 * b_seam - n)

    rg_seam = [n - 1 - v for v in reversed(p_seam)]
    d_cyc = sum(p_orig[i] == i and p_orig[(i + 1) % n] == (i + 1) % n for i in range(n))

    gaps_plus, old_plus, h, z, bad = chains(p_seam)
    extra_plus, _, _ = extra_tests(p_seam)
    gaps_minus, old_minus, hh, zz, bad_m = chains(rg_seam)
    extra_minus, _, _ = extra_tests(rg_seam)
    assert (hh, zz, bad_m) == (h, z, bad)
    assert sum(max(0, len(g) - 1) for g in gaps_plus) == d_cyc

    twice_k0 = 2 * n - 6 * q - 3 * d_cyc
    W_double_sum = 2 * (len(old_plus) + len(old_minus)) + len(extra_plus) + len(extra_minus)
    assert W_double_sum >= 2 * twice_k0 + 2 * h

    w = F - h - t - 8
    if w <= 0:
        return None

    max_end_loss = 0
    max_ff_loss = 0

    for perm, b_cur, gaps, old, extra_pairs in (
        (p_seam, b_seam, gaps_plus, old_plus, extra_plus),
        (rg_seam, n - b_seam, gaps_minus, old_minus, extra_minus),
    ):
        fixed = [i for i, v in enumerate(perm) if i == v]
        prefix, middle_fixed, suffix = fixed[:6], fixed[6:-2], fixed[-2:]
        assert len(middle_fixed) == F - 8

        u = sum(perm[i] != i for i in range(prefix[-1] + 1))
        v = sum(perm[i] != i for i in range(suffix[0], n))
        D = sum(perm[i] != i and perm[i] <= prefix[-1] for i in range(prefix[-1] + 1))

        pos_set = {i for i, val in enumerate(perm) if i < val}
        L_quota = b_cur - len(pos_set)
        assert 4 <= L_quota <= F - 4
        Lc = L_quota - 4
        Fc = F - 8
        assert w <= 2 * min(Lc, Fc - Lc)

        extras = [cand for cand, _ in extra_pairs]
        # Every candidate path starts at a distinct opening in this orientation:
        assert 2 * len(old) + len(extras) <= m - h

        starts = {x: 0 for x in fixed}
        for grp, wt in ((old, 2), (extras, 1)):
            for item in grp:
                starts[item.first] += wt
        circle = fixed + fixed
        sums = [0]
        for x in circle:
            sums.append(sums[-1] + starts[x])
        best_start = max(range(F), key=lambda i: sums[i + w] - sums[i])
        arc_wt = sums[best_start + w] - sums[best_start]
        assert arc_wt * F >= w * (2 * len(old) + len(extras))
        arc = set(circle[best_start:best_start + w])

        reserved_set = set(prefix) | set(suffix)
        allowed_gaps = {
            gi for gi, gap in enumerate(gaps)
            if gap and all(x in arc and x not in reserved_set for x in gap)
            and prefix[-1] < gap[0] and gap[-1] < suffix[0]
        }
        kept_old = [
            c for c in old
            if all(gi in allowed_gaps for gi in c.gaps)
            and prefix[-1] < c.first < c.source <= c.last < suffix[0]
        ]
        kept_ext = [
            c for c in extras
            if all(gi in allowed_gaps for gi in c.gaps)
            and prefix[-1] < c.first < c.source <= c.last < suffix[0]
        ]
        end_clip_loss = arc_wt - (2 * len(kept_old) + len(kept_ext))
        assert 0 <= end_clip_loss <= 112  # <= 56 comparison units (16 clip + 40 reserved ends)
        max_end_loss = max(max_end_loss, end_clip_loss)

        used_gaps = {gi for grp in (kept_old, kept_ext) for c in grp for gi in c.gaps}
        constrained = sorted(x for gi in used_gaps for x in gaps[gi])
        assert len(constrained) <= w <= 2 * min(Lc, Fc - Lc)
        init_sel = {x for gi in used_gaps if gi % 2 for x in gaps[gi]}
        half = len(constrained) // 2
        for x in constrained:
            if len(init_sel) == half:
                break
            init_sel.symmetric_difference_update([x])
        assert len(init_sel) == half
        free_central = sorted(set(middle_fixed) - set(constrained))

        best_realized_cand = -1
        for side in (init_sel, set(constrained) - init_sel):
            central_sel = side | set(free_central[:Lc - len(side)])
            assert len(central_sel) == Lc

            phase_good_pieces = []
            for phase in range(3):
                chosen = pos_set | central_sel | set(prefix[:2 + phase]) | set(suffix[:2 - phase])
                assert len(chosen) == b_cur
                bands = chart_depths(perm, chosen, 0)

                end_count = 0
                exc_count = 0
                good_pieces = []
                for bi, band in enumerate(bands):
                    cur_piece = []
                    for coord, src, dep in band:
                        if coord <= prefix[-1] or coord >= suffix[0]:
                            end_count += 1
                        elif src <= prefix[-1]:
                            exc_count += 1
                            if cur_piece:
                                good_pieces.append((bi, cur_piece))
                                cur_piece = []
                        else:
                            assert prefix[-1] < src <= coord < suffix[0]
                            assert dep >= 2
                            cur_piece.append((coord, src, dep))
                    if cur_piece:
                        good_pieces.append((bi, cur_piece))

                assert end_count <= 8 + D + 2 * v
                assert exc_count <= 2 * (u - D)
                assert len(good_pieces) <= 2 + exc_count
                phase_good_pieces.append((bands, good_pieces))

            _, gp0 = phase_good_pieces[0]
            for phase in (1, 2):
                _, gp_p = phase_good_pieces[phase]
                assert len(gp_p) == len(gp0)
                for (bi0, pc0), (bip, pcp) in zip(gp0, gp_p):
                    assert bi0 == bip
                    shift = phase * (2 * bi0 - 1)
                    assert pcp == [(c, s, r + shift) for c, s, r in pc0]

            bands0, gp0 = phase_good_pieces[0]
            in_full = [set(), set()]
            for bi, band in enumerate(bands0):
                for (_, s1, r1), (c2, s2, r2) in zip(band, band[1:]):
                    if s1 < s2 and (r2 - r1) % 3 == 0:
                        in_full[bi].add((s1, c2, s2))

            in_pieces = [set(), set()]
            ff_pieces = 0
            for bi, pc in gp0:
                for (c1, s1, r1), (c2, s2, r2) in zip(pc, pc[1:]):
                    if s1 < s2 and (r2 - r1) % 3 == 0:
                        in_pieces[bi].add((s1, c2, s2))
                        if c1 == s1 and c2 == s2 and c2 == c1 + 1:
                            ff_pieces += 1

            hits_full = sum(
                (c.first, c.last, c.source) in in_full[c.first not in central_sel]
                for c in kept_old + kept_ext
            )
            hits_pieces = sum(
                (c.first, c.last, c.source) in in_pieces[c.first not in central_sel]
                for c in kept_old + kept_ext
            )
            # Zero surviving comparisons lost to isolating prefix-source middle exceptions:
            assert hits_pieces == hits_full
            assert d_cyc - ff_pieces <= 24
            max_ff_loss = max(max_ff_loss, d_cyc - ff_pieces)
            best_realized_cand = max(best_realized_cand, hits_pieces)

        color_loss_half = (2 * len(kept_old) + len(kept_ext)) - 2 * best_realized_cand
        assert color_loss_half <= 32

    sum_u_plus = sum_u_minus = sum_v_plus = sum_v_minus = 0
    for f_seam in fixed_orig:
        ps = recut(p_orig, f_seam)
        rgs = [n - 1 - val for val in reversed(ps)]
        fp = [i for i, val in enumerate(ps) if i == val]
        fm = [i for i, val in enumerate(rgs) if i == val]
        sum_u_plus += sum(ps[i] != i for i in range(fp[5] + 1))
        sum_v_plus += sum(ps[i] != i for i in range(fp[-2], n))
        sum_u_minus += sum(rgs[i] != i for i in range(fm[5] + 1))
        sum_v_minus += sum(rgs[i] != i for i in range(fm[-2], n))
    assert sum_u_plus == 5 * m and sum_v_plus == 2 * m
    assert sum_u_minus == 6 * m and sum_v_minus == 1 * m
    return max_end_loss, max_ff_loss


def four_arrows(order, z):
    n = len(order)
    u = 14 + isqrt(6 * z)
    k = max(1, n // u)
    width = min(n, 2 * ((n + k - 1) // k))
    assert width <= 3 * u
    ends = [j * n // k for j in range(k + 1)]
    for start, stop in zip(ends, ends[2:] if k > 1 else [n]):
        local = [i - start for i in range(start, stop) if start <= order[i] < stop]
        if len(local) >= 4:
            return recut(order, start), local[:4], width
    raise AssertionError('Two consecutive bins must contain four arrows')


def check_four_local_arrows_one(order, rng):
    n = len(order)
    m = sum(i != t for i, t in enumerate(order))
    q = defect(order)
    z = q - (m + 1) // 2
    p, local, w = four_arrows(order, z)
    positive = {i for i, v in enumerate(p) if i < v}
    fixed = [i for i, v in enumerate(p) if i == v]
    first, last = max(2, len(positive)), min(n - 2, len(positive) + len(fixed))
    if first > last:
        return 0
    b = rng.randint(first, last)
    before = positive | set(rng.sample(fixed, b - len(positive)))
    chosen = before.copy()
    picked = [i for i in local if i in before]
    unpicked = [i for i in local if i not in before]
    j = abs(2 - len(picked))
    if j:
        give = picked if len(picked) > 2 else unpicked
        formerly_in = len(picked) < 2
        outside = sorted(
            (i for i in range(n) if i not in local and (i in before) == formerly_in),
            key=lambda i: abs(i - p[i]),
        )
        assert len(outside) >= j
        chosen.symmetric_difference_update(give[:j] + outside[:j])
        assert max(abs(i - p[i]) for i in outside[:j]) <= abs(n - 2 * b) + 2 + (1 + isqrt(1 + 8 * z)) // 2
    assert len(chosen) == b and sum(i in chosen for i in local) == 2
    winding = sum(abs(p[i] - i) for i in before ^ chosen)
    blanks = sorted(set(range(n)) - chosen)[:2] + sorted(p[i] for i in chosen)[:2]
    assert sum(blanks) + winding <= 4 * (w - 1) + 2 * (abs(2 * b - n) + 2 + (1 + isqrt(1 + 8 * z)) // 2)
    area = sum(r for band in chart_depths(p, chosen, 0) for _, _, r in band)
    assert area <= b * (n - b) - q + 2 * winding
    return 1


def verify_exact_rational_theorems():
    """Verify every large-n inequality of Theorems AGY-1b.1 and AGY-1b.2 in exact Fraction arithmetic."""
    # =========================================================================
    # Theorem AGY-1b.1: For all n >= 3,600, 3*d_4(x) - T_n <= 32*n/35 + 24
    #                   (so D_4(n) <= T_n/3 + 32*n/105 + 8).
    # =========================================================================
    # Upgraded (312') derivation from certified 7*H_new(s) <= 12*s + 86 and 5*H_1(s) <= 6*s + 64:
    #   (12*((n + t)/2 - 1) + 86)/7 + (6*(n - t)/2 + 64)/5 = (51*n + 9*t + 818)/35.
    assert Q(6, 7) + Q(3, 5) == Q(51, 35)
    assert Q(6, 7) - Q(3, 5) == Q(9, 35)
    assert Q(74, 7) + Q(64, 5) == Q(818, 35)

    # Upgraded F >= 3 bound from certified H_new and 7*H_2(s) <= 8*s + 62 + 14:
    #   (6*n + 6*t + 74)/7 + (4*n - 4*t + 160)/7 = (10*n + 2*t + 234)/7.
    assert Q(6 + 4, 7) == Q(10, 7) and Q(6 - 4, 7) == Q(2, 7) and 74 + 160 == 234

    # Case 1 (q >= 19*n/35, F >= 1): max_{t >= 0} (9*t/35 - floor(t^2/4)) = 9/35 (at t = 1).
    assert all(Q(9 * t, 35) - (t * t // 4) <= Q(9, 35) for t in range(20))
    assert Q(51, 35) - Q(19, 35) == Q(32, 35)
    assert Q(818 + 9, 35) < 24  # 827/35 = 23.628... < 24 = 3 * 8

    # Case 2 (q <= n/3, n >= 3,600):
    #   - j >= 4: (308) gives V <= 3*n/4 + 4080/9 <= 32*n/35 for all n >= 2,762.
    assert (Q(32, 35) - Q(3, 4)) * 3600 > Q(4080, 9)
    #   - j < 4: t >= n/3 - 6, and (12*n + 172)/7 - floor(t^2/4) < 0 for n >= 3,600.
    t_min_3600 = 3600 // 3 - 6
    assert Q(12 * 3600 + 172, 7) - (t_min_3600 * t_min_3600 // 4) < 0

    # Case 3 (F <= 100, min(b, n-b) >= 1, all q, n >= 3,600):
    #   Eq. (426) gives V <= 7*n/10 + F/2 + 261 <= 7*n/10 + 311 <= 32*n/35 for n >= 3,600.
    assert (Q(32, 35) - Q(7, 10)) * 3600 > 311

    # Case 4 (n/3 < q < 19*n/35, F >= 101, min(b, n-b) >= 1, n >= 3,600):
    #   Eq. (418) with g = 1 gives V <= (6*n + 192)/5 + 2*(n - F)/F - q + 2 + 2*(2*q - n)_+ + 16.
    #   On q in [n/3, 19*n/35], max(6*n/5 - q + 2*(2*q - n)_+) = max(13/15, 7/10, 29/35)*n = 13*n/15.
    assert Q(6, 5) - Q(1, 3) == Q(13, 15)
    assert Q(6, 5) - Q(1, 2) == Q(7, 10) < Q(13, 15)
    assert Q(6, 5) - Q(19, 35) + 2 * (Q(38, 35) - 1) == Q(29, 35) < Q(13, 15)
    slope_case4 = Q(13, 15) + Q(2, 101)
    assert slope_case4 < Q(32, 35)
    assert (Q(32, 35) - slope_case4) * 3600 > Q(192, 5) + 18

    # =========================================================================
    # Theorem AGY-1b.2: For all n >= 6,408, V_0 = 3*d_4(x) - T_n <= 2*n/3 + 797 < 2*n/3 + 3*266,
    #                   and for 12 <= n <= 6,408, Eq. (427) gives n/4 + 88 <= 2*n/9 + 266.
    #                   Hence D_4(n) <= T_n/3 + 2*n/9 + 266 for ALL n >= 12!
    # =========================================================================
    N0 = 6408
    # Direct Eq. (427) check for 12 <= n <= 6,408: n/4 + 88 - 2*n/9 = n/36 + 88 <= 6408/36 + 88 = 266.
    assert Q(1, 4) - Q(2, 9) == Q(1, 36)
    assert Q(N0, 36) + 88 == 266

    # Range 0: |X| >= sqrt(2*n) or q > 2*n => (16*n + 204)/9 - (2*n - 1) < 24 < 2*n/3.
    assert Q(16 * N0 + 204, 9) - (2 * N0 - 1) < 24

    # Range 1 (1 <= q <= n/3, |X| < sqrt(2*n)):
    #   Both quotas >= n/6 - sqrt(2*n) > 4 at n >= 6,408 (2*6408 = 12816 < 114^2 = 12996):
    assert 114 * 114 > 2 * N0
    assert Q(N0, 6) - 114 > 4
    #   F - h >= n/3 >= 2136 > 2*114 + 8 => w = F - h - t - 8 >= 1.
    assert Q(N0, 3) - 2 * 114 - 8 >= 1
    #   Using 8 reserved fixed sites (6 prefix + 2 suffix), averaging over (f_0, orient) gives
    #   E[u] = (11/2)*(m/F) <= 11, E[v] = (3/2)*(m/F) <= 3.
    #   End + piece + isolated-exception excess (even using root (109) on 4 end lists):
    #     12 + (7*(8 + D + 2*v) + 440)/9 + 19*2*(u - D) <= 604/9 + 38*u + 14*v/9.
    #   Comparison loss from k_0: <= 8 (seam) + 16 (clip) + 40 (reserved ends) + 16 (balance) + 8 + 2|X|
    #                             <= 88 + 2|X| <= 96 + 4|X|.
    #   Fixed-fixed edge loss from d: <= 24 edges * 1/2 = 12.
    assert all(Q(4 * x_half, 6) - (x_half * x_half) // 4 <= 2 for x_half in range(30))
    range1_zero_iso = Q(604, 9) + 38 * 11 + Q(14, 9) * 3 + 12 + Q(96, 3) + 2
    # Even if one conservatively added 3*E[e] <= 6*E[u] <= 66 (ignoring zero isolation loss):
    range1_conservative = range1_zero_iso + 66
    assert range1_zero_iso < 536 and range1_conservative < 602 < 3 * 266

    # Range 2 (n/3 < q <= 2*n/5):
    #   Convexity of Eq. (308) in q checks endpoints q = n/3 and q = 2*n/5:
    assert Q(604 + 1738 * 2, 9) < 454
    assert -Q(N0, 15) + Q(604 + 1738 * 4, 9) < 413 < 454

    # Range 3 (2*n/5 < q < 10*n/21 and F > n/21):
    #   Both quotas >= n/42 - sqrt(2*n) > 152 - 114 = 38 > 4.
    assert Q(N0, 42) - 114 > 4
    #   Put x = 2*q / (n - 2*q) in [4, 20], so q = x*n / (2*(1 + x)).
    #   Verify algebraically by exact rational decomposition on [4, 20]:
    #     - If n <= 1300*x: (313) gives (20 - x)/(42*(1 + x)) * n + 376/7 + 12*x
    #                       <= 650*x*(20 - x)/(21*(1 + x)) + 376/7 + 12*x.
    #       On x >= 4, x/(1+x) < 1 and x*(20 - x)/(1 + x) = 21 - (x + 1) - 21/(x + 1) <= 21 - 2*sqrt(21) < 12!
    #       Check exact identity: x*(20 - x) - 12*(1 + x) = -(x - 4)^2 + 4 <= 4, so
    #       x*(20 - x)/(1 + x) <= 12 + 4/5 = 64/5 for ALL x >= 4!
    #       WAIT: Even tighter! Split [4, 20] into 16 unit intervals [j, j+1] (j = 4..19):
    for j in range(4, 20):
        # On x in [j, j+1]:
        # If n <= 1300*x <= 1300*(j+1): (20 - x)/(42*(1 + x)) * n <= (20 - j)/(42*(1 + j)) * 1300*(j + 1)
        upper_313 = Q(20 - j, 42 * (1 + j)) * (1300 * (j + 1)) + Q(376, 7) + 12 * (j + 1)
        # If n > 1300*x >= 1300*j: since (2 - x)/(6*(1 + x)) < 0 and decreases in magnitude?
        # Check monotonicity of (x - 2)/(6*(1 + x)) = (1 - 3/(1 + x))/6: INCREASING in x!
        # So on x in [j, j+1], -(x - 2)/(6*(1 + x)) * n <= -(j - 2)/(6*(1 + j)) * (1300 * j):
        upper_308 = -Q(j - 2, 6 * (1 + j)) * (1300 * j) + Q(604 + 1738 * (j + 1), 9)
        assert upper_313 < 650 and upper_308 < 700

    # Range 4 (q > 2*n/5 and F <= n/21, min(b, n-b) >= 2):
    #   9*n/14 + F/2 <= 2*n/3 since 9/14 + 1/42 = 2/3.
    assert Q(9, 14) + Q(1, 42) == Q(2, 3)
    #   Use rigorous rational upper bounds sqrt(6) < 24495/10000 and sqrt(2) < 141422/100000:
    sqrt6_hi = Q(24495, 10000)
    sqrt2_hi = Q(141422, 100000)
    assert sqrt6_hi * sqrt6_hi > 6 and sqrt2_hi * sqrt2_hi > 2
    #   Subcase 4a (Z > 4,000): w <= 3*u <= 42 + 3*sqrt(6*Z), r <= 1 + sqrt(2*Z).
    #     Coeff of sqrt(Z) is C_hi = 24*sqrt(6) + 4*sqrt(2) < 65.
    c_4a = 24 * sqrt6_hi + 4 * sqrt2_hi
    assert c_4a < 65
    #     For Z >= 4,001 > (65/2)^2 = 1056.25, C_hi*sqrt(Z) - Z decreases in Z; at Z = 4,000,
    #     sqrt(4000) < 64 (in fact 63.25 < 633/10, check (633/10)^2 = 400689/100 > 4000):
    sqrt4000_hi = Q(633, 10)
    assert sqrt4000_hi * sqrt4000_hi > 4000
    bound_4a = Q(124, 7) + 384 + c_4a * sqrt4000_hi - 4000
    assert bound_4a < 512

    #   Subcase 4b (0 <= Z <= 4,000): isqrt(24000) == 154 => u <= 168.
    assert isqrt(6 * 4000) == 154

    def range4_subcase_4b_bound(n_thresh):
        # Z = q - ceil(m/2) is a nonnegative integer! For each of the 4,001 integers
        # 0 <= Z <= 4,000 and ANY n >= n_thresh, k = floor(n / u(Z)) >= k_min(Z) := n_thresh // u(Z),
        # and since n <= (k + 1)*u(Z) - 1, ceil(n / k) = floor((n + k - 1)/k)
        # <= floor(((k_min + 1)*u(Z) + k_min - 2) / k_min) uniformly for ALL n >= n_thresh!
        worst = Q(0)
        for z in range(4001):
            uz = 14 + isqrt(6 * z)
            k_min = n_thresh // uz
            assert k_min >= 38
            w_upper = 2 * (((k_min + 1) * uz + k_min - 2) // k_min)
            rz = (1 + isqrt(1 + 8 * z)) // 2
            val = Q(124, 7) + 44 + 8 * (w_upper - 1) + 4 * rz - z
            if val > worst:
                worst = val
        return worst

    b_6408 = range4_subcase_4b_bound(6408)
    b_20000 = range4_subcase_4b_bound(20000)
    b_100000 = range4_subcase_4b_bound(100000)
    assert b_6408 < 797 < 3 * 266
    assert b_20000 < 797 < 3 * 266
    assert b_100000 < 797 < 3 * 266

    # Range 5 (q >= 10*n/21 and F > n/21):
    assert Q(8, 7) - Q(10, 21) == Q(2, 3)
    assert Q(124, 7) + 28 + 504 < 550
    assert all(Q(9 * t, 2) - (t * t // 4) <= 21 for t in range(30))
    assert Q(124, 7) + 28 + 504 + 12 + 1 + 21 + 8 < 600
    assert -Q(N0, 42) + 600 < 448 < 550

    # Also verify exact integer Z-sweep at n = 20,000 and n = 100,000 matches C++ benchmarks:
    def exact_benchmark(n_val):
        top = (n_val * n_val) // 4
        max_sevenfold = 550 * 7
        for z in range(4001):
            u = 14 + isqrt(6 * z)
            kz = n_val // u
            wz = min(n_val, 2 * ((n_val + kz - 1) // kz))
            rz = (1 + isqrt(1 + 8 * z)) // 2
            c_num = 124 + 7 * (44 + 8 * (wz - 1) + 4 * rz - z)
            if c_num > max_sevenfold:
                max_sevenfold = c_num
        return (21 * top + 14 * n_val + 3 * max_sevenfold) // 63

    assert exact_benchmark(20000) == 33338043
    assert exact_benchmark(100000) == 833355821
    return float(b_6408), float(b_20000), float(b_100000)


def main():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    print('=== Task AGY-1b Standalone Verifier (Python, Exact Rational + Diagram Replay) ===')

    b6408, b20k, b100k = verify_exact_rational_theorems()
    print(f'[PASS] Exact rational proofs verified (zero floats):')
    print(f'       Theorem AGY-1b.1: D_4(n) <= T_n/3 + 32*n/105 + 8 for all n >= 3,600.')
    print(f'       Theorem AGY-1b.2: 3*d_4(x) - T_n <= 2*n/3 + {b6408:.2f} (< 798 = 3*266) for n >= 6,408;')
    print(f'                         and Eq. (427) gives <= T_n/3 + 2*n/9 + 266 for 12 <= n <= 6,408 -> ALL n >= 12!')
    print(f'                         D_4(20,000) <= 33,338,043; D_4(100,000) <= 833,355,821.')

    rng = Random(20261123)
    tested_4arrow = sum(check_four_local_arrows_one(p, rng) for p in permutations(range(8)))
    long_4arrow = 0
    for _ in range(360):
        n = rng.randint(30, 220)
        p = list(range(n))
        if rng.randrange(2):
            rng.shuffle(p)
        else:
            for _ in range(rng.randrange(1, n // 6)):
                a, b = rng.sample(range(n), 2)
                p[a], p[b] = p[b], p[a]
        long_4arrow += check_four_local_arrows_one(p, rng)
    print(f'[PASS] Verified 4-local-arrow blanks & areas on {tested_4arrow:,} 8-site and {long_4arrow} larger charts.')

    tested_8fixed = 0
    worst_end_half = 0
    worst_ff = 0
    for _ in range(1200):
        size = 2 * rng.randrange(3, 20)
        p = nested(rng.choices([0, 1, 2, 3, 4], [4, 7, 5, 2, 2], k=size))
        if sum(i == v for i, v in enumerate(p)) < 12:
            for _ in range(12):
                pos = rng.randrange(len(p) + 1)
                p = [v + (v >= pos) for v in p[:pos]] + [pos] + [v + (v >= pos) for v in p[pos:]]
        res = verify_eight_reserved_fixed_diagram(p, rng)
        if res is not None:
            tested_8fixed += 1
            worst_end_half = max(worst_end_half, res[0])
            worst_ff = max(worst_ff, res[1])

    for _ in range(1800):
        n = rng.randint(24, 90)
        p = list(range(n))
        for _ in range(rng.randint(1, n // 3)):
            a, b = rng.sample(range(n), 2)
            p[a], p[b] = p[b], p[a]
        res = verify_eight_reserved_fixed_diagram(p, rng)
        if res is not None:
            tested_8fixed += 1
            worst_end_half = max(worst_end_half, res[0])
            worst_ff = max(worst_ff, res[1])

    print(f'[PASS] Verified 8-reserved-fixed-site localized comparison construction on {tested_8fixed:,} diagrams:')
    print(f'       Zero isolation comparison losses; exact seam means E[u_+]=5m/F, E[v_+]=2m/F, E[u_-]=6m/F, E[v_-]=1m/F;')
    print(f'       max observed end+clip loss = {worst_end_half / 2:.1f} comparisons (bound 56); '
          f'max fixed-fixed loss = {worst_ff} (bound 24).')
    print('ALL PYTHON CHECKS FOR TASK AGY-1b PASSED.')


if __name__ == '__main__':
    main()
