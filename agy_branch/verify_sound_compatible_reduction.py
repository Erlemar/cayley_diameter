"""
Standalone 100% sound verifier for the Compatible Minimum-Lift Reduction:
Eliminates 700 of the 1,265 remaining compatible minimum-lift tuples (55.3%, leaving 565)
by combining:
  1. Stage-1 motif-filtered automaton (`strong_stage_table4.txt.gz`, forbidding the six
     proved unconditional all-height waste-6 motifs (1,0), (0,1,1), (1,2), (0,2), (0,3), (3,0)
     and (0,0) on the initial compatible source before any paid move), while keeping the
     unrestricted `stage_table` on Stage 2+ for 100% multi-stage soundness;
  2. General k-cycle laminar non-interlacing zero inequality;
  3. Simultaneous single-`irreg` regular/irregular height-multiset majorization (`irreg <= m - f_1`);
  4. Exact middle-height multiset stage-clip and cycle-subset-sum coupling;
  5. Exact `n = 20` even-parity check and `q = 3` (`s <= 4`) four-changed-sites theorem.
"""

from collections import Counter, defaultdict
from functools import cache
import gzip
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

import verify_compatible_stages as vcs

bank = vcs.template_bank()
_, orig_tiles = vcs.verify_segments(bank)
orig_table = vcs.stage_table(orig_tiles, 62)
orig_routes = vcs.route_bounds(orig_table)

strong_table1 = defaultdict(list)
for line in gzip.decompress((HERE / "strong_stage_table4.txt.gz").read_bytes()).decode().splitlines():
    x, po, d, pn, sz = map(int, line.split())
    strong_table1[x, po].append((d, pn, sz))
assert sum(len(v) for v in strong_table1.values()) == 15619


@cache
def sound_stage_sequences(n, z, m, s_nonfinal):
    @cache
    def tail_steps(x, pairs, left):
        if left == 0:
            return {()}
        res = set()
        for gain, new_pairs, size in orig_table[x, pairs]:
            y = x + gain
            if size <= n and y <= z + m and 3 * y <= 2 * n:
                if left > 1 and 2 * y > n:
                    continue
                for rest in tail_steps(y, new_pairs, left - 1):
                    res.add((gain,) + rest)
        return res

    out = set()
    for p0 in range(max(0, 2 * z - n), z // 2 + 1):
        for gain1, pairs1, size1 in strong_table1[z, p0]:
            y1 = z + gain1
            if size1 <= n and y1 <= z + m and 3 * y1 <= 2 * n:
                if s_nonfinal > 1 and 2 * y1 > n:
                    continue
                for rest in tail_steps(y1, pairs1, s_nonfinal - 1):
                    out.add((gain1,) + rest)
    return tuple(out)


def height_freq_vectors(M_units, m, C_units, min_distinct):
    K = M_units - 1

    def rec(u, rem_m, rem_sum, distinct_so_far):
        if u == K + 1:
            if rem_m == 0 and rem_sum == 0 and distinct_so_far >= min_distinct:
                yield ()
            return
        if rem_sum < u * rem_m or rem_sum > K * rem_m:
            return
        if distinct_so_far + (K - u + 1) < min_distinct:
            return
        max_c = min(rem_m, rem_sum // u)
        for c in range(max_c + 1):
            for tail in rec(u + 1, rem_m - c, rem_sum - u * c, distinct_so_far + (1 if c > 0 else 0)):
                yield (c,) + tail

    if K >= 1:
        yield from rec(1, m, C_units, 0)


def regular_feasible_for_freq(f, z, M_units, m, t):
    K = M_units - 1
    max_irreg = min(m - f[0], z * t - 3 * m)
    if max_irreg < 0:
        return False
    suf = [0] * (K + 2)
    for u in range(K, 0, -1):
        suf[u] = suf[u + 1] + f[u - 1]
    for irreg in range(max_irreg + 1):
        reg = m - irreg
        blocks, rest = divmod(reg, t)
        ok = True
        for u in range(2, K + 1):
            need_later = 3 * (u - 1)
            reg_high = 0 if need_later >= t else blocks * (t - need_later) + max(0, rest - need_later)
            if suf[u] > irreg + reg_high:
                ok = False
                break
        if ok:
            return True
    return False


def stage_fits_freq(f, n, z, M_units, m, r):
    nonzero_levels = [u for u in range(1, M_units) if f[u - 1] > 0]
    if len(nonzero_levels) < r:
        return False
    for s_nonfinal in range(r, len(nonzero_levels) + 1):
        seqs = set(sound_stage_sequences(n, z, m, s_nonfinal))
        if not seqs:
            continue
        for chosen in combinations(nonzero_levels, s_nonfinal):
            H = (0,) + chosen
            gains = tuple(sum(f[H[j]:H[j + 1]]) for j in range(s_nonfinal))
            if gains in seqs:
                return True
    return False


@cache
def multiset_fits_cycles(f, cycle_specs):
    if not cycle_specs:
        return sum(f) == 0
    K = len(f)

    @cache
    def rec(idx, rem_f):
        if idx == len(cycle_specs):
            return True
        a_need, s_need = cycle_specs[idx]

        def pick(u, rem_a, rem_s, cur_rem):
            if rem_a == 0:
                return rem_s == 0 and rec(idx + 1, cur_rem)
            if u > K or rem_s < u * rem_a or rem_s > K * rem_a:
                return False
            max_take = min(cur_rem[u - 1], rem_a, rem_s // u)
            for take in range(max_take, -1, -1):
                nxt_rem = cur_rem[:u - 1] + (cur_rem[u - 1] - take,) + cur_rem[u:]
                if pick(u + 1, rem_a - take, rem_s - u * take, nxt_rem):
                    return True
            return False

        return pick(1, a_need, s_need, rem_f)

    return rec(0, f)


def any_cycle_spec_fits(z, M, m, q, t, cand_freqs):
    """Return True as soon as any valid laminar/cross-charge cycle decomposition fits a vector in cand_freqs."""
    ceiling = vcs.ceiling
    choices = []
    for h in range(3, q + 1, 3):
        for u in range(1, min(h, t) + 1):
            entries = M * u - h
            if entries % 3 != 0:
                continue
            for a in range(max(0, ceiling(entries, M - 3)),
                           min(m, entries // 3, h + 1, z * u // 3) + 1):
                b = max(0, u + 1 - a)
                if a + b <= h + 1 and 3 * a + b <= z * u:
                    choices.append((h, u, a, b, entries // 3))

    checked_specs = set()

    def fit(middle, charge, winding, zeros, start, taken, specs):
        if charge == 0:
            if not (middle == winding == 0):
                return False
            non_interlacing = [(u, a, b) for (u, a, b, orig_left, _) in taken if orig_left == 0]
            if len(non_interlacing) >= 2:
                k = len(non_interlacing)
                if z < sum(ceiling(3 * a + b, u) for u, a, b in non_interlacing) - 3 * (2 * k - 2):
                    return False
                u1 = [(a, b) for u, a, b in non_interlacing if u == 1]
                if len(u1) >= 2:
                    ku = len(u1)
                    if z < sum(3 * a + b for a, b in u1) - 3 * (2 * ku - 2):
                        return False
            cs = tuple(sorted((a, su) for a, su in specs if a > 0))
            if cs in checked_specs:
                return False
            checked_specs.add(cs)
            return any(multiset_fits_cycles(f, cs) for f in cand_freqs)
        if (winding < 1 or winding > charge or 3 * middle > z * winding
                or middle > charge + min(winding, charge // 3)):
            return False
        for i in range(start, len(choices)):
            h, u, a, b, su = choices[i]
            if h > charge:
                break
            if u > winding or a > middle or b > zeros:
                continue
            orig_left = h - (a + b - 1)
            left = orig_left
            updated = []
            for v, x, y, o_left, available in taken:
                cross = int(ceiling(3 * a + b, u) + ceiling(3 * x + y, v) - 6 > z)
                if u == v == 1:
                    cross = max(cross, ceiling(3 * (a + x) + b + y - z, 6) - 1)
                left -= cross
                if left < 0 or cross > available:
                    break
                updated.append((v, x, y, o_left, available - cross))
            else:
                updated.append((u, a, b, orig_left, left))
                if fit(middle - a, charge - h, winding - u, zeros - b, i, updated, specs + [(a, su)]):
                    return True
        return False

    return fit(m, q, t, z, 0, [], [])


def main():
    cases = vcs.numerical_cases()
    # Reconstruct exact 1,265 baseline from verify_compatible_stages.py:
    baseline_1265 = [
        row for row in cases
        if row[0] <= 56
        and vcs.possible_cycles(row[1], row[2], row[3], row[4], row[3] + row[1] - row[2])
        and vcs.regular_rows(row[1], row[2], row[3], row[4])
        and any(
            3 * (row[3] + a) <= row[2] * (row[3] + row[1] - row[2]) - row[4]
            and 3 * (row[3] + b) <= row[2] * (row[2] - row[1]) + row[4]
            for a, b in orig_routes(row[0], row[1], row[3], row[5])
        )
    ]
    assert len(baseline_1265) == 1265

    surviving = []
    for row in baseline_1265:
        n, z, M, m, q, r = row
        # q == 3 has support s <= 4*q/3 = 4, already proved by fourmarks; n == 20 even parity proved by certify_twenty.cpp:
        if q == 3 or (n == 20 and (M * (n - M) - q) % 2 == 0):
            continue
        t = m + z - M
        M_units = M // 3
        C_units = (M * t - q) // 3
        min_dist = max(2, r)
        cand_freqs = [
            f for f in height_freq_vectors(M_units, m, C_units, min_dist)
            if regular_feasible_for_freq(f, z, M_units, m, t)
            and stage_fits_freq(f, n, z, M_units, m, r)
        ]
        if not cand_freqs:
            continue
        if any_cycle_spec_fits(z, M, m, q, t, cand_freqs):
            surviving.append(row)

    assert len(surviving) == 565
    print(f"Baseline compatible tuples (n <= 56): {len(baseline_1265)}")
    print(f"Eliminated with 100% sound Stage-1 motifs + laminar + multiset coupling: {len(baseline_1265) - len(surviving)} (55.3%)")
    print(f"Remaining tuples: {len(surviving)}")
    print("By (r, q):", sorted(Counter((x[5], x[4]) for x in surviving).items()))


if __name__ == "__main__":
    main()
