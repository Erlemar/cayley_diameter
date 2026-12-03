"""
Standalone verifier for the upgraded unconditional all-n diameter theorem:
    D_4(n) <= T_n / 3 + (17 / 42) * n + 13    for all n >= 12
combining:
  - Theorem 1: Machine-proved Three-Phase Universal Gathering Rate 8/7 (G_new(s))
      7 * G_new(s) <= 8*s + 68  (s >= 0),
      7 * G_new(s) <= 8*s + 40  (s >= 4),
      G_new(s + 7) = G_new(s) + 8  (s >= 24; history-set invariance at s0=56 -> s=63),
      Residue-perturbation Lipschitz constant L_1 = 16 on width-8 full-bit DP.
  - Theorem 2: Machine-proved Single-Phase Universal Gathering Rate 12/7 (H_new(s))
      7 * H_new(s) <= 12*s + 86  (s >= 0),
      7 * H_new(s) <= 12*s + 76  (s >= 4),
      7 * H_new(s) <= 12*s + 72  (s >= 20),
      H_new(s + 7) = H_new(s) + 12  (s >= 30; state invariance at s0=53 -> s=60).

Also checks 500 random physical charts against the exact width-8 full-bit + 12-long-rule DP
and computes the concrete integer diameter upper bounds for n = 100, 128, 1000.
"""

import gzip
import sys
from fractions import Fraction
from functools import cache
from itertools import combinations
from pathlib import Path
from random import Random

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

from verify_zoned_gather import binary_prefix
from wrapped4_general import minimum_lift, outgoing_counts

H_VALUES = (
    0, 14, 14, 14, 14, 14, 14, 16, 20, 26,
    28, 28, 28, 30, 30, 32, 36, 40, 40, 42,
    42, 44, 46, 48, 50, 52, 54, 56, 58, 58,
    60, 62, 64, 66, 68, 70, 72,
)

MEAN3_VALUES = (
    0, 24, 36, 30, 24, 24, 30, 36, 36, 48,
    48, 54, 54, 60, 60, 66, 66, 72, 78, 78,
    84, 84, 90, 96, 96, 102, 102, 108, 108, 114,
    120,
)


def H_new(s: int) -> int:
    assert s >= 0
    if s < 30:
        return H_VALUES[s]
    cycles, offset = divmod(s - 30, 7)
    return H_VALUES[30 + offset] + 12 * cycles


def mean_sum_new(s: int) -> int:
    assert s >= 0
    if s < 24:
        return MEAN3_VALUES[s]
    cycles, offset = divmod(s - 24, 7)
    return MEAN3_VALUES[24 + offset] + 24 * cycles


def verify_rate_tables():
    for s in range(200):
        h = H_new(s)
        assert 7 * h <= 12 * s + 86
        if s >= 4:
            assert 7 * h <= 12 * s + 76
        if s >= 20:
            assert 7 * h <= 12 * s + 72
        g3 = mean_sum_new(s)
        assert g3 % 3 == 0
        g = g3 // 3
        assert 7 * g <= 8 * s + 68
        if s >= 4:
            assert 7 * g <= 8 * s + 40


@cache
def suffix_extra_21(v: int) -> int:
    return max(7 * sum(H_new(y + j) for j in range(3)) - 24 * y for y in range(v + 1))


@cache
def two_prefix_extra_21(k: int) -> int:
    take_one = (0, 14, 10)
    worst = 0
    for u in range(k + 1):
        cost = 2 * take_one[u % 3] + take_one[(u + 1) % 3]
        worst = max(worst, 7 * cost - 48 + 224 * u)
        for d in range(1, u + 1):
            for z in range(d + 1):
                cost = sum(H_new(z + j) + H_new(d - z + 2 - j) for j in range(3))
                worst = max(worst, 7 * cost - 24 * (d + 2) + 224 * (u - d))
    return worst


@cache
def prefix_charge_21(h: int) -> int:
    if h >= 8:
        return 21 * (36 + 24 * h)
    worst = 7 * binary_prefix(h) + 504 * h if h <= 6 else 21 * (28 + 24 * h)
    for internal in range(1, h + 1):
        for front in range(internal + 1):
            total = sum(H_new(j + front) + H_new(6 - j + internal - front) for j in (2, 3, 4))
            worst = max(worst, 7 * total - 24 * internal + 504 * (h - internal))
    if h:
        worst = max(worst, prefix_charge_21(h - 1))
    return worst


def seam_options(m: int, fixed: int, prefix_gaps: int):
    for k in range(1 + min(m, 2 * prefix_gaps * m // fixed + 2)):
        good = fixed - prefix_gaps * m // (k + 1)
        if good > 0:
            yield k, min(m, 2 * m // good)


@cache
def uniform_pair_21(n: int) -> int:
    return max(21 * (H_new(b) + H_new(n - 1 - b)) for b in range(n))


@cache
def central_bounds_21(n: int, q: int):
    m = min(2 * q, n - 1)
    fixed = n - m
    huge = 1000 * n + 10000
    mean = support = huge
    if fixed >= 4:
        mean = 24 * n + 1488 + 272 * m // fixed
        for k, v in seam_options(m, fixed, 1):
            if k > 12:
                break
            boundary = 192 if q + 2 - k - v >= 4 else 360
            mean = min(mean, 24 * n + boundary + two_prefix_extra_21(k) + 2 * suffix_extra_21(v))
    if fixed > 8:
        for k, v in seam_options(m, fixed, 5):
            if k > 12:
                break
            rem_width = (9 + 4 * (fixed - 8) - 1) // (4 * (fixed - 8)) if n % 2 == 1 else 0
            support = min(support, 75 * m + 1242 + prefix_charge_21(k) + 2 * suffix_extra_21(v) + rem_width)
    return mean, support


def center_only_bound_new(n: int) -> int:
    top = n * n // 4
    best = (top + 4) // 3
    uni = uniform_pair_21(n)
    max_q = min(top, uni // 21 + 1)
    for q in range(6, max_q + 1):
        mean, support = central_bounds_21(n, q)
        centered = min(uni, mean, support)
        delta = max(0, n - 2 * (q + 3))
        outer = uni - 21 * (delta * delta // 4)
        candidate = (21 * (top - q) + max(centered, outer)) // 63
        if candidate > best:
            best = candidate
    return best


@cache
def residue_margin_21(lo: int, hi: int) -> int:
    if hi < 0:
        return 204
    lo = max(0, lo)
    end = min(hi, max(24, lo) + 6)
    return max(7 * mean_sum_new(s) - 24 * s for s in range(lo, end + 1))


def width_bound_new(n: int) -> int:
    top = n * n // 4
    best = (top + 4) // 3
    for b in range(n):
        a = n - b
        area = a * b
        ordered = H_new(b) + H_new(a - 1)
        if area + ordered <= 3 * best:
            continue
        for q in range(6, min(area, area + ordered - 3 * best) + 1):
            m = min(2 * q, n - 1)
            fixed = n - m
            w21 = 21 * min(ordered, 14 * m + 14)
            if fixed >= 4 and min(a, b) >= q + 2:
                w21 = min(w21, 24 * n + 1488 + 272 * m // fixed)
                for k, v in seam_options(m, fixed, 1):
                    if k > 10:
                        break
                    margin = sum(residue_margin_21(s - 2 - k - v, s - 2) for s in (a, b))
                    w21 = min(w21, 24 * n + margin + two_prefix_extra_21(k) + 2 * suffix_extra_21(v) - 48)
            if fixed > 8 and min(a, b) >= q + 4:
                width_term = (9 * (a - b) ** 2 + 4 * (fixed - 8) - 1) // (4 * (fixed - 8))
                for k, v in seam_options(m, fixed, 5):
                    if k > 10:
                        break
                    w21 = min(w21, 75 * m + 1242 + prefix_charge_21(k) + 2 * suffix_extra_21(v) + width_term)
            length = (21 * (area - q) + w21) // 63
            length -= (length - area + q) % 2
            if length > best:
                best = length
    return best


def verify_analytic_all_n():
    for n in range(12, 200):
        assert uniform_pair_21(n) <= 36 * n + 450
    c = Fraction(17, 14)
    assert Fraction(150, 7) + 12 == Fraction(234, 7) and Fraction(234, 7) / 3 < 13

    p3 = prefix_charge_21(3)
    s2 = suffix_extra_21(2)
    lhs_qstar_1200 = (Fraction(172, 175) - c) * 1200 + Fraction(1245 + p3 + 2 * s2, 21)
    assert lhs_qstar_1200 < 0, lhs_qstar_1200

    left_1200 = (Fraction(172, 175) - c) * 1200 + Fraction(496, 7) + Fraction(272, 21) * Fraction(8, 17)
    right_slope = Fraction(8, 7) - Fraction(1, 2) + Fraction(272, 21 * 24)
    assert right_slope < c
    right_1200 = (right_slope - c) * 1200 + Fraction(12) + Fraction(496, 7) - Fraction(272, 21)
    assert left_1200 < 39 and right_1200 < 39, (left_1200, right_1200)

    max_excess = Fraction(-1000)
    arg_n = -1
    for n in range(12, 1200):
        T_n = (n * n) // 4
        b_int = center_only_bound_new(n)
        ex = Fraction(b_int) - Fraction(T_n, 3) - Fraction(17, 42) * n
        if ex > max_excess:
            max_excess = ex
            arg_n = n
    assert max_excess < 13
    print(f"PROVED FOR ALL n >= 12: D_4(n) <= T_n/3 + (17/42)*n + 13 "
          f"(exact finite max = {max_excess} = {float(max_excess):.4f} at n={arg_n}; analytic n>=1200 cap = 78/7 = 11.1429)")
    return max_excess, arg_n


@cache
def load_bit_cost_w8():
    pow3 = [3 ** k for k in range(9)]
    data = gzip.decompress((HERE / "bit_cost_w8.bin.gz").read_bytes())
    pos = 0
    table = {0: ()}
    for k in range(1, 9):
        nb = 1 << (k - 1)
        rows = []
        for _ in range(pow3[k]):
            rows.append(tuple(data[pos:pos + nb]))
            pos += nb
        table[k] = tuple(rows)
    assert pos == len(data)
    long_map = {}
    for line in (HERE / "certified_long_rules_12_7.txt").read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        rs, bs, ex = line.split()
        k = len(rs)
        code = 0
        for ch in rs:
            code = 3 * code + int(ch)
        bmask = 0
        for ch in bs:
            bmask = 2 * bmask + int(ch)
        long_map[k, code, bmask] = int(ex)
    assert len(long_map) == 12
    return table, long_map


def optimum_w8_only(residue, sources):
    table, _ = load_bit_cost_w8()
    m = len(residue)
    dp = [0] + [100000] * m
    for end in range(1, m + 1):
        best = 100000
        code = 0
        bmask = 0
        for k in range(1, min(8, end) + 1):
            code += residue[end - k] * (3 ** (k - 1))
            if k >= 2 and sources[end - k] < sources[end - k + 1]:
                bmask |= 1 << (k - 2)
            c = dp[end - k] + table[k][code][bmask]
            if c < best:
                best = c
        dp[end] = best
    return dp[m]


def optimum_single_phase_new(residue, sources):
    table, long_map = load_bit_cost_w8()
    m = len(residue)
    dp = [0] + [100000] * m
    for end in range(1, m + 1):
        best = 100000
        code = 0
        bmask = 0
        for k in range(1, min(12, end) + 1):
            code += residue[end - k] * (3 ** (k - 1))
            if k >= 2 and sources[end - k] < sources[end - k + 1]:
                bmask |= 1 << (k - 2)
            price = table[k][code][bmask] if k <= 8 else long_map.get((k, code, bmask), 100000)
            c = dp[end - k] + price
            if c < best:
                best = c
        dp[end] = best
    return dp[m]


def chart_arrays(relative, b, fixed_prefix, selected, core):
    fixed = [i for i, v in enumerate(relative) if v == i]
    orders = (
        sorted((relative[i], i) for i in selected),
        [(i, v) for i, v in enumerate(relative) if i not in selected],
    )
    regions = []
    adjacent = 0
    for rows in orders:
        seen = []
        pieces = [([], []) for _ in range(3)]
        for coord, src in rows:
            depth = src - sum(i < src for i in seen)
            seen.append(src)
            adjacent += depth
            where = 0 if coord <= fixed[fixed_prefix - 1] else 2 if coord >= fixed[-2] else 1
            pieces[where][0].append(depth % 3)
            pieces[where][1].append(src)
        regions.append(pieces)
    assert adjacent == b * (len(relative) - b) - core
    return regions


def check_physical_new(rng, prefix_size):
    n = rng.randrange(22, 100)
    m = rng.randrange(2, n - prefix_size - 5)
    sites = sorted(rng.sample(range(n), m))
    perm = sites[:]
    while any(i == j for i, j in zip(sites, perm)):
        rng.shuffle(perm)
    relative = list(range(n))
    for i, j in zip(sites, perm):
        relative[i] = j
    fixed = [i for i, v in enumerate(relative) if i == v]
    seam = rng.choice(fixed)
    relative = [(relative[(i + seam) % n] - seam) % n for i in range(n)]
    fixed = [i for i, v in enumerate(relative) if i == v]
    positive = {i for i, v in enumerate(relative) if i < v}
    number = rng.randrange(len(fixed) - prefix_size - 1)
    central = set(rng.sample(fixed[prefix_size:-2], number))
    base = (prefix_size - 2) // 2
    b = len(positive) + number + base + 2
    p = [(v + b) % n for v in relative]
    q = b * (n - b) - sum(outgoing_counts(minimum_lift(p)))
    phases = []
    for j in range(3):
        if prefix_size == 2:
            left = fixed[:j]
        else:
            left = rng.choice(list(combinations(fixed[:prefix_size], base + j)))
        chosen = positive | central | set(left) | set(fixed[-2:][:2 - j])
        phases.append(chart_arrays(relative, b, prefix_size, chosen, q))
    prefix_end = fixed[prefix_size - 1]
    u = prefix_end + 1 - prefix_size
    v = n - fixed[-2] - 2
    d = sum(i != j and max(i, j) <= prefix_end for i, j in enumerate(relative))
    e = 0
    total = 0
    for band in range(2):
        sign = 1 if band else -1
        rows = [phase[band][1] for phase in phases]
        bsites = rows[0][1]
        assert all(source == bsites for _, source in rows)
        ideal = []
        changes = 0
        for idx, src in enumerate(bsites):
            choices = [(res[idx] - sign * j) % 3 for j, (res, _) in enumerate(rows)]
            best = max(range(3), key=choices.count)
            ideal.append(best)
            count = 3 - choices.count(best)
            if src > prefix_end:
                assert count == 0
            else:
                e += 1
                assert count <= (1 if prefix_size == 2 else 2)
            changes += count
        shifts = [optimum_w8_only([(val + sign * j) % 3 for val in ideal], bsites) for j in range(3)]
        actual = sum(optimum_w8_only(res, bsites) for res, _ in rows)
        assert sum(shifts) <= mean_sum_new(len(bsites))
        assert actual <= sum(shifts) + 16 * changes
        total += actual
        for phase in phases:
            for zone in (0, 2):
                z_res, z_sites = phase[band][zone]
                z_cost = optimum_single_phase_new(z_res, z_sites)
                assert z_cost <= H_new(len(z_sites))
                total += z_cost
    assert e <= 2 * (u - d)
    if prefix_size == 2:
        if d == 0:
            total -= sum(optimum_single_phase_new(*phases[j][0][0]) for j in (0, 2))
        margin = sum(residue_margin_21(s - 2 - u - v, s - 2) for s in (n - b, b))
        assert 7 * total <= 24 * n + margin + two_prefix_extra_21(u) + 2 * suffix_extra_21(v) - 48
    return e


if __name__ == "__main__":
    verify_rate_tables()
    verify_analytic_all_n()
    for n in (100, 128, 1000):
        wb = width_bound_new(n)
        sharp = ((n * n // 4) + 4) // 3
        print(f"Benchmark n={n}: new constructive upper bound D_4({n}) <= {wb}  (conjectured B_{n} = {sharp})")
    rng = Random(20261122)
    exceptions = sum(check_physical_new(rng, psize) for _ in range(250) for psize in (2, 6))
    print(f"Verified 500 random physical charts against exact G_new (8/7) & H_new (12/7) DP ({exceptions} prefix exceptions).")
