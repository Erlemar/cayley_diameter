r"""Standalone pure-Python verifier for Task AGY-8
("Repair the ten-bin bound", S_3 \wr S_10 < S_30 under the restored fixed-run filter).

Usage (zero external dependencies beyond Python stdlib):
  python3 -B -W error verify_ten_twisted_triples_restored.py
  python3 -B -W error verify_ten_twisted_triples_restored.py --cert-file ten_bin_restored_certificates.txt

Independently verifies:
  [1/5] Exact 6-site H table, 4-class quotient algebra C = {{0},{1,2},{3,4},{5}}, exact 6-site two-part & cut-preserving
        tables (with relaxed total-length Dijkstra queue and physical 6-site word + common_cut(3) replay), and Burnside
        orbit count (10! + ...)/10 = 363,288 (|S_3 \wr S_10| = 10! * 6^10 = 219,419,659,468,800).
  [2/5] Physical replay & common_cut audit of all 9,186 minimal local SeedTiles (36,744 Klein-4 images: 1,236 at n=12,
        4,249 at n=15, 3,697 at n=18, 2 at n=21, and 2 at n=24) in ten_bin_restored_certificates.txt.
  [3/5] Pure-Python verification of Stage 4 across all 758 Stage-2/3 survivor cyclic orbits:
          - verifies every orbit has canonical cyclic form, full range Delta = 10, and fails uncontracted cover/pre-sort,
          - reproduces 758 -> 16 cyclic orbits (11 dihedral classes) when 3*b*(L-b) is omitted in ch_L,
          - reproduces 758 -> 451 cyclic orbits (368 at t=22, 78 at t=23, 5 at t=24) -> 190 dihedral + inversion
            symmetry classes (142 + 43 + 5) when 3*b*(L-b) + ((L==4)?1:2) is restored,
          - explicitly verifies the physical 30-site symmetry transfer (under C_2 x D_10, order 40) from all 451
            residual cyclic orbits onto their canonical representatives among the 190 symmetry classes.
  [4/5] End-to-end physical 30-site word assembly & replay on {0..29} for newly required constructions:
          - all 100 odd (0,0,1,9) boards across all 5 t=24 residual classes (<= 75 turns via join_two + insert_many),
          - all 20 odd (0,0,1,9) boards on the hard t=22 Class 18 y=(0,6,5,8,9,2,1,7,3,4) (combining 24-site 2+8
            SeedTiles, cut-preserving insert_many + join_two words, and contracted fixed-run words, all <= 75 turns),
          - literal 30-site contracted fixed-run sorting word (ts.front + 6-site exchanges + ts.back, 75 <= 76 turns).
  [5/5] Certified sharp 76-turn even witness x_* = R_15 o (0 1) in S_3 \wr S_10: d_2(x_*) = 224 (even sign in S_30,
        hence d_4(x_*) >= 76 = B_30) and physical replay of an explicit 76-turn sorting word on {0..29}, establishing
        max_{x in S_3 \wr S_10} d_4(x) = 76 = B_30.
"""

from collections import deque
from heapq import heapify, heappop, heappush
from itertools import combinations, permutations
from pathlib import Path
import argparse
import math

UNITS = tuple(permutations(range(3)))
MIR3 = tuple(UNITS.index(tuple(2 - p[2 - i] for i in range(3))) for p in UNITS)
CLS_OF = (0, 1, 1, 2, 2, 3)
PAR6 = (0, 1, 1, 0, 0, 1)

T24_CLASSES = (
    (0, 6, 7, 8, 9, 5, 1, 2, 3, 4),
    (1, 6, 7, 8, 9, 0, 5, 2, 3, 4),
    (2, 6, 7, 8, 9, 0, 1, 5, 3, 4),
    (3, 6, 7, 8, 9, 0, 1, 2, 5, 4),
    (4, 6, 7, 8, 9, 0, 1, 2, 3, 5),
)

HARD_T22_CLASS_18 = (0, 6, 5, 8, 9, 2, 1, 7, 3, 4)


def shifted_word(word, start, n):
    return tuple(((start + abs(m) - 1) % n + 1) * (1 if m > 0 else -1) for m in word)


def undo_word(word):
    return tuple(-m for m in reversed(word))


def mirror_word(word, n):
    return tuple((-1 if m > 0 else 1) * (n - abs(m) - 2) for m in word)


def apply_circle_word(state, word):
    n = len(state)
    arr = list(state)
    for mv in word:
        assert 1 <= abs(mv) <= n
        st = abs(mv) - 1
        i0, i1, i2, i3 = st, (st + 1) % n, (st + 2) % n, (st + 3) % n
        a, b, c, d = arr[i0], arr[i1], arr[i2], arr[i3]
        if mv > 0:
            arr[i0], arr[i1], arr[i2], arr[i3] = b, c, d, a
        else:
            arr[i0], arr[i1], arr[i2], arr[i3] = d, a, b, c
    return tuple(arr)


def physical_word(tile):
    sig, b, fw, bw = tile
    return tuple(fw) + shifted_word(bw, b, len(sig))


def check_tile(tile):
    sig, b, fw, bw = tile
    n = len(sig)
    assert sorted(sig) == list(range(n)) and 0 <= b <= n
    assert all(1 <= abs(m) <= n - 3 for m in fw) and all(1 <= abs(m) <= n - 3 for m in bw)
    start = tuple((v + b) % n for v in sig)
    assert apply_circle_word(start, physical_word(tile)) == tuple(range(n))


def step_cut(n, cut, direction, move):
    inside = (cut - abs(move) + 1) % n
    if not 1 <= inside <= 3:
        return cut
    if move > 0:
        return cut + (4 - inside if direction > 0 else -1)
    return cut + (1 if direction > 0 else -inside)


def common_cut(tile, d):
    sig, b, front, back = tile
    n = len(sig)
    la = ra = d
    for m in front:
        la = step_cut(n, la, -1, m)
        ra = step_cut(n, ra, 1, m)
    lc = rc = d
    for m in undo_word(back):
        lc = step_cut(n, lc, -1, m)
        rc = step_cut(n, rc, 1, m)
    return ra <= b + lc and la >= b - n + rc


def klein4_equivalents(t0):
    sig, e, fw, bw = t0
    n = len(sig)
    sig_inv = [0] * n
    for i, v in enumerate(sig):
        sig_inv[v] = i
    t_inv = (tuple(sig_inv), (n - e) % n, undo_word(bw), undo_word(fw))
    out = []
    for base in (t0, t_inv):
        check_tile(base)
        out.append(base)
        bs, be, bf, bb = base
        sr = tuple(n - 1 - bs[n - 1 - i] for i in range(n))
        tr = (sr, (n - be) % n, mirror_word(bf, n), mirror_word(bb, n))
        check_tile(tr)
        out.append(tr)
    return out


def exchange_word(start, a, b, n):
    out = []
    if b % 3 == 0:
        for off in range(0, b, 3):
            for head in range(a - 1, -1, -1):
                out.append((start + off + head) % n + 1)
    elif a % 3 == 0:
        for off in range(a - 3, -1, -3):
            for head in range(b):
                out.append(-((start + off + head) % n + 1))
    else:
        raise ValueError("exchange_word requires multiple of 3")
    return tuple(out)


def join_two(left, right):
    s, b, af, ab = left
    t, d, bf, bb = right
    n, h = len(s), len(t)
    sz = n + h
    first = tuple(af) + shifted_word(bf, n, sz) + exchange_word(b, n - b, d, sz)
    second = exchange_word(n - b, h - d, b, sz) + tuple(ab) + shifted_word(bb, n, sz)
    out = (tuple(s) + tuple(n + v for v in t), b + d, first, second)
    check_tile(out)
    return out


def _embedded(n, cuts, i):
    return i + 3 * sum(1 + (i - d) // n for d in cuts)


def _packet_starts(n, packets, cuts, one_interval=False):
    starts = [0] * len(cuts)
    for residue in set(d % n for d in cuts):
        group = [j for j, d in enumerate(cuts) if d % n == residue]
        if one_interval:
            group.sort(key=lambda j: (-cuts[j], packets[j][1], j))
        else:
            group.sort(key=lambda j: (packets[j][1], packets[j][0] + residue - cuts[j], j))
        for k, j in enumerate(group):
            starts[j] = _embedded(n, cuts, cuts[j]) - 3 * (len(group) - k)
    return starts


def _rotate_lift(w, move):
    n = len(w)
    i = abs(move) - 1
    a = [w[j % n] + (j // n) * n for j in range(i, i + 4)]
    res = a[1:] + a[:1] if move > 0 else a[-1:] + a[:-1]
    for j, v in enumerate(res, i):
        w[j % n] = v - (j // n) * n


def _stage(n, packets, before, after, move=0, one_interval=False):
    size = n + 3 * len(packets)
    w = [None] * size
    lengths = [0] * size
    old_src = [_embedded(n, before, i) for i in range(n)]
    old_dst = [_embedded(n, after, i) for i in range(n)]
    p_src = _packet_starts(n, packets, before, one_interval)
    p_dst = _packet_starts(n, packets, after, one_interval)

    def assign(src, dst, width):
        lengths[dst % size] = width
        for j in range(width):
            w[(src + j) % size] = dst + j - ((src + j) // size) * size

    start = abs(move) - 1
    for i in range(n):
        target = i
        k = (i - start) % n
        if move and k < 4:
            if move > 0:
                target += 3 if k == 0 else -1
            else:
                target += -3 if k == 3 else 1
        assign(old_src[i], old_dst[target % n] + (target // n) * size, 1)
    for src, dst in zip(p_src, p_dst):
        assign(src, dst, 3)
    assert sum(w) == size * (size - 1) // 2
    result = []

    def emit(at, sign):
        letter = sign * (at % size + 1)
        _rotate_lift(w, letter)
        result.append(letter)

    if move:
        length = _embedded(n, before, start + 3) - _embedded(n, before, start)
        assert length % 3 == 0
        for offset in range(0, length, 3):
            if move > 0:
                emit(_embedded(n, before, start) + offset, 1)
            else:
                emit(_embedded(n, before, start + 3) - 3 - offset, -1)

    while True:
        for i, a in enumerate(w):
            left = lengths[a % size]
            if not left:
                continue
            j = i + left
            b = w[j % size] + (j // size) * size
            if a < b:
                continue
            right = lengths[b % size]
            if left == 1 and right == 3:
                emit(i, 1)
            elif left == 3 and right == 1:
                emit(i, -1)
            else:
                assert left == right == 3
                for k in range(3):
                    emit(i + k, -1)
            break
        else:
            assert w == list(range(size))
            return result


def insert_many(tile, intervals):
    sigma, b, front, back = tile
    n = len(sigma)
    intervals = sorted(intervals, key=lambda x: x[0])
    if not intervals:
        return tile
    packets, pieces = [], []
    extra = added_left = inside_area = inside_length = 0
    for d, (delta, e, inner_front, inner_back) in intervals:
        h = len(delta)
        assert 0 <= d < n and (not pieces or pieces[-1][0] != d)
        assert 0 <= e <= h and h % 3 == 0 and e % 3 == 0 and common_cut(tile, d)
        pieces.append((d, d + extra, delta, inner_front, inner_back))
        packets.extend([(d, -1)] * (e // 3) + [(d, 1)] * ((h - e) // 3))
        extra += h
        added_left += e
        inside_area += e * (h - e)
        inside_length += len(inner_front) + len(inner_back)
    size, offset = n + extra, b + added_left
    signs = [sign for _, sign in packets]
    cuts = [d for d, _ in packets]
    goals = [d + (b if sign > 0 else b - n) for d, sign in packets]

    def advance(word):
        nonlocal cuts
        result = []
        for m in word:
            ends = [step_cut(n, x, sign, m) for x, sign in zip(cuts, signs)]
            assert all(sign * (g - x) >= 0 for sign, g, x in zip(signs, goals, ends))
            outside = [y if sign * m > 0 else x for x, y, sign in zip(cuts, ends, signs)]
            if cuts != outside:
                result.extend(_stage(n, packets, cuts, outside, one_interval=True))
            result.extend(_stage(n, packets, outside, ends, m, one_interval=True))
            cuts = ends
        return result

    first = [mv for _, at, _, inner_front, _ in pieces for mv in shifted_word(inner_front, at, size)]
    first.extend(advance(front))
    mid = [max(x, b) if sign > 0 else min(x, b) for x, sign in zip(cuts, signs)]
    if mid != cuts:
        first.extend(_stage(n, packets, cuts, mid, one_interval=True))
        cuts = mid
    second = advance(shifted_word(back, b, n))
    if cuts != goals:
        second.extend(_stage(n, packets, cuts, goals, one_interval=True))
    second = list(shifted_word(second, -offset, size))
    for _, at, _, _, inner_back in pieces:
        second.extend(shifted_word(inner_back, at, size))
    old = [i + sum(len(delta) for d, _, delta, _, _ in pieces if d <= i) for i in range(n)]
    embedded = list(range(size))
    for i, v in enumerate(sigma):
        embedded[old[i]] = old[v]
    for _, at, delta, _, _ in pieces:
        embedded[at:at + len(delta)] = [at + v for v in delta]
    cross_area = offset * (size - offset) - b * (n - b) - inside_area
    assert len(first) + len(second) == len(front) + len(back) + inside_length + cross_area // 3
    out_tile = (tuple(embedded), offset, tuple(first), tuple(second))
    check_tile(out_tile)
    return out_tile

ORBITS_758 = (
    (0,1,7,8,9,6,5,2,3,4), (0,2,7,8,9,6,1,5,3,4), (0,3,7,8,9,6,1,2,5,4), (0,4,6,7,8,9,5,1,2,3), (0,4,7,8,9,6,1,2,3,5), (0,5,4,7,8,9,6,1,2,3),
    (0,5,6,4,8,9,7,1,2,3), (0,5,6,7,8,4,9,1,2,3), (0,5,6,7,8,9,1,4,2,3), (0,5,6,7,8,9,2,1,4,3), (0,5,6,7,8,9,3,1,2,4), (0,5,6,7,8,9,4,1,2,3),
    (0,5,6,7,8,9,4,1,3,2), (0,5,6,7,8,9,4,2,1,3), (0,5,6,7,8,9,4,3,2,1), (0,5,6,7,9,8,4,1,2,3), (0,5,6,8,7,9,4,1,2,3), (0,5,6,8,9,7,1,2,3,4),
    (0,5,6,9,8,7,4,1,2,3), (0,5,7,6,8,9,4,1,2,3), (0,5,7,6,9,8,1,2,3,4), (0,5,7,8,6,9,1,2,3,4), (0,5,7,8,9,1,6,2,3,4), (0,5,7,8,9,2,1,6,3,4),
    (0,5,7,8,9,3,1,2,6,4), (0,5,7,8,9,4,1,2,3,6), (0,5,7,8,9,6,1,2,3,4), (0,5,7,8,9,6,1,2,4,3), (0,5,7,8,9,6,1,3,2,4), (0,5,7,8,9,6,1,4,3,2),
    (0,5,7,8,9,6,2,1,3,4), (0,5,7,8,9,6,3,2,1,4), (0,5,7,8,9,6,4,2,3,1), (0,5,7,9,8,6,1,2,3,4), (0,5,8,7,6,9,4,1,2,3), (0,5,8,7,9,6,1,2,3,4),
    (0,5,9,7,8,6,4,1,2,3), (0,5,9,8,7,6,1,2,3,4), (0,6,1,8,9,7,5,2,3,4), (0,6,2,8,9,7,1,5,3,4), (0,6,3,8,9,7,1,2,5,4), (0,6,4,8,9,7,1,2,3,5),
    (0,6,5,7,8,9,4,1,2,3), (0,6,5,7,9,8,1,2,3,4), (0,6,5,8,7,9,1,2,3,4), (0,6,5,8,9,1,7,2,3,4), (0,6,5,8,9,2,1,7,3,4), (0,6,5,8,9,3,1,2,7,4),
    (0,6,5,8,9,4,1,2,3,7), (0,6,5,8,9,7,1,2,3,4), (0,6,5,8,9,7,1,2,4,3), (0,6,5,8,9,7,1,3,2,4), (0,6,5,8,9,7,1,4,3,2), (0,6,5,8,9,7,2,1,3,4),
    (0,6,5,8,9,7,3,2,1,4), (0,6,5,8,9,7,4,2,3,1), (0,6,5,9,8,7,1,2,3,4), (0,6,7,1,9,8,5,2,3,4), (0,6,7,2,9,8,1,5,3,4), (0,6,7,4,9,8,1,2,3,5),
    (0,6,7,5,8,9,1,2,3,4), (0,6,7,5,9,1,8,2,3,4), (0,6,7,5,9,2,1,8,3,4), (0,6,7,5,9,4,1,2,3,8), (0,6,7,5,9,8,1,2,3,4), (0,6,7,5,9,8,1,2,4,3),
    (0,6,7,5,9,8,1,3,2,4), (0,6,7,5,9,8,1,4,3,2), (0,6,7,5,9,8,2,1,3,4), (0,6,7,5,9,8,3,2,1,4), (0,6,7,5,9,8,4,2,3,1), (0,6,7,8,1,9,5,2,3,4),
    (0,6,7,8,2,9,1,5,3,4), (0,6,7,8,3,9,1,2,5,4), (0,6,7,8,5,1,9,2,3,4), (0,6,7,8,5,2,1,9,3,4), (0,6,7,8,5,3,1,2,9,4), (0,6,7,8,5,9,1,2,3,4),
    (0,6,7,8,5,9,1,2,4,3), (0,6,7,8,5,9,1,3,2,4), (0,6,7,8,5,9,1,4,3,2), (0,6,7,8,5,9,2,1,3,4), (0,6,7,8,5,9,3,2,1,4), (0,6,7,8,5,9,4,2,3,1),
    (0,6,7,8,9,1,2,5,3,4), (0,6,7,8,9,1,3,2,5,4), (0,6,7,8,9,1,4,2,3,5), (0,6,7,8,9,1,5,2,3,4), (0,6,7,8,9,1,5,2,4,3), (0,6,7,8,9,1,5,3,2,4),
    (0,6,7,8,9,1,5,4,3,2), (0,6,7,8,9,2,1,3,5,4), (0,6,7,8,9,2,1,4,3,5), (0,6,7,8,9,2,1,5,3,4), (0,6,7,8,9,2,1,5,4,3), (0,6,7,8,9,2,5,1,3,4),
    (0,6,7,8,9,3,1,2,4,5), (0,6,7,8,9,3,1,2,5,4), (0,6,7,8,9,3,1,5,2,4), (0,6,7,8,9,3,2,1,5,4), (0,6,7,8,9,3,5,2,1,4), (0,6,7,8,9,4,1,2,3,5),
    (0,6,7,8,9,4,1,2,5,3), (0,6,7,8,9,4,1,3,2,5), (0,6,7,8,9,4,1,5,3,2), (0,6,7,8,9,4,2,1,3,5), (0,6,7,8,9,4,3,2,1,5), (0,6,7,8,9,4,5,2,3,1),
    (0,6,7,8,9,5,1,2,3,4), (0,6,7,8,9,5,1,2,4,3), (0,6,7,8,9,5,1,3,2,4), (0,6,7,8,9,5,1,3,4,2), (0,6,7,8,9,5,1,4,2,3), (0,6,7,8,9,5,1,4,3,2),
    (0,6,7,8,9,5,2,1,3,4), (0,6,7,8,9,5,2,1,4,3), (0,6,7,8,9,5,2,3,1,4), (0,6,7,8,9,5,2,4,3,1), (0,6,7,8,9,5,3,1,2,4), (0,6,7,8,9,5,3,2,1,4),
    (0,6,7,8,9,5,3,2,4,1), (0,6,7,8,9,5,4,1,3,2), (0,6,7,8,9,5,4,2,1,3), (0,6,7,8,9,5,4,2,3,1), (0,6,7,8,9,5,4,3,2,1), (0,6,7,9,5,8,1,2,3,4),
    (0,6,7,9,8,1,5,2,3,4), (0,6,7,9,8,2,1,5,3,4), (0,6,7,9,8,3,1,2,5,4), (0,6,7,9,8,4,1,2,3,5), (0,6,7,9,8,5,1,2,4,3), (0,6,7,9,8,5,1,3,2,4),
    (0,6,7,9,8,5,1,4,3,2), (0,6,7,9,8,5,2,1,3,4), (0,6,7,9,8,5,3,2,1,4), (0,6,7,9,8,5,4,2,3,1), (0,6,8,5,9,7,1,2,3,4), (0,6,8,7,5,9,1,2,3,4),
    (0,6,8,7,9,1,5,2,3,4), (0,6,8,7,9,2,1,5,3,4), (0,6,8,7,9,3,1,2,5,4), (0,6,8,7,9,4,1,2,3,5), (0,6,8,7,9,5,1,3,2,4), (0,6,8,7,9,5,1,4,3,2),
    (0,6,8,7,9,5,2,1,3,4), (0,6,8,7,9,5,3,2,1,4), (0,6,8,7,9,5,4,2,3,1), (0,6,8,9,7,1,2,3,4,5), (0,6,9,8,5,7,1,2,3,4), (0,6,9,8,7,1,5,2,3,4),
    (0,6,9,8,7,2,1,5,3,4), (0,6,9,8,7,3,1,2,5,4), (0,6,9,8,7,4,1,2,3,5), (0,6,9,8,7,5,1,4,3,2), (0,6,9,8,7,5,2,1,3,4), (0,6,9,8,7,5,3,2,1,4),
    (0,6,9,8,7,5,4,2,3,1), (0,7,5,8,9,6,1,2,3,4), (0,7,6,5,8,9,4,1,2,3), (0,7,6,5,9,8,1,2,3,4), (0,7,6,8,5,9,1,2,3,4), (0,7,6,8,9,1,5,2,3,4),
    (0,7,6,8,9,2,1,5,3,4), (0,7,6,8,9,3,1,2,5,4), (0,7,6,8,9,4,1,2,3,5), (0,7,6,8,9,5,2,1,3,4), (0,7,6,8,9,5,3,2,1,4), (0,7,6,8,9,5,4,2,3,1),
    (0,7,6,9,8,1,2,3,4,5), (0,7,8,6,9,1,2,3,4,5), (0,7,8,9,1,6,2,3,4,5), (0,7,8,9,2,1,6,3,4,5), (0,7,8,9,3,1,2,6,4,5), (0,7,8,9,5,1,2,3,4,6),
    (0,7,8,9,6,1,2,3,4,5), (0,7,8,9,6,1,2,3,5,4), (0,7,8,9,6,1,2,4,3,5), (0,7,8,9,6,1,2,5,4,3), (0,7,8,9,6,1,3,2,4,5), (0,7,8,9,6,1,4,3,2,5),
    (0,7,8,9,6,1,5,3,4,2), (0,7,8,9,6,2,1,3,4,5), (0,7,8,9,6,3,2,1,4,5), (0,7,8,9,6,4,2,3,1,5), (0,7,8,9,6,5,2,3,4,1), (0,7,9,8,6,1,2,3,4,5),
    (0,8,6,7,5,9,4,1,2,3), (0,8,7,5,9,6,1,2,3,4), (0,8,7,6,5,9,1,2,3,4), (0,8,7,6,9,1,5,2,3,4), (0,8,7,6,9,2,1,5,3,4), (0,8,7,6,9,3,1,2,5,4),
    (0,8,7,6,9,4,1,2,3,5), (0,8,7,6,9,5,3,2,1,4), (0,8,7,6,9,5,4,2,3,1), (0,8,7,9,6,1,2,3,4,5), (0,9,6,7,8,5,4,1,2,3), (0,9,7,8,5,6,1,2,3,4),
    (0,9,7,8,6,1,5,2,3,4), (0,9,7,8,6,2,1,5,3,4), (0,9,7,8,6,3,1,2,5,4), (0,9,7,8,6,4,1,2,3,5), (0,9,7,8,6,5,4,2,3,1), (0,9,8,7,6,1,2,3,4,5),
    (1,0,6,7,8,9,5,4,2,3), (1,0,6,8,9,7,5,2,3,4), (1,0,7,6,9,8,5,2,3,4), (1,0,7,8,6,9,5,2,3,4), (1,0,7,8,9,6,2,5,3,4), (1,0,7,8,9,6,3,2,5,4),
    (1,0,7,8,9,6,4,2,3,5), (1,0,7,8,9,6,5,2,3,4), (1,0,7,8,9,6,5,2,4,3), (1,0,7,8,9,6,5,3,2,4), (1,0,7,8,9,6,5,4,3,2), (1,0,8,9,7,6,2,3,4,5),
    (1,4,6,7,8,9,0,5,2,3), (1,5,4,7,8,9,0,6,2,3), (1,5,6,0,8,9,7,4,2,3), (1,5,6,7,0,9,8,4,2,3), (1,5,6,7,8,0,9,4,2,3), (1,5,6,7,8,4,0,9,2,3),
    (1,5,6,7,8,9,0,2,3,4), (1,5,6,7,8,9,0,2,4,3), (1,5,6,7,8,9,0,3,2,4), (1,5,6,7,8,9,0,4,2,3), (1,5,6,7,8,9,0,4,3,2), (1,5,6,7,8,9,4,0,2,3),
    (1,5,6,7,9,8,0,4,2,3), (1,5,6,8,7,9,0,4,2,3), (1,5,6,8,9,0,7,2,3,4), (1,5,6,9,8,7,0,4,2,3), (1,5,7,6,8,9,0,4,2,3), (1,5,7,6,9,0,8,2,3,4),
    (1,5,7,8,6,0,9,2,3,4), (1,5,7,8,9,0,2,6,3,4), (1,5,7,8,9,0,3,2,6,4), (1,5,7,8,9,0,4,2,3,6), (1,5,7,8,9,6,0,2,3,4), (1,5,8,7,6,9,0,4,2,3),
    (1,5,9,7,8,6,0,4,2,3), (1,6,0,7,9,8,5,2,3,4), (1,6,0,8,7,9,5,2,3,4), (1,6,0,8,9,7,2,5,3,4), (1,6,0,8,9,7,3,2,5,4), (1,6,0,8,9,7,4,2,3,5),
    (1,6,0,8,9,7,5,2,3,4), (1,6,0,8,9,7,5,2,4,3), (1,6,0,8,9,7,5,3,2,4), (1,6,0,8,9,7,5,4,3,2), (1,6,0,9,8,7,5,2,3,4), (1,6,3,8,9,0,7,2,5,4),
    (1,6,4,8,9,0,7,2,3,5), (1,6,5,0,9,8,7,2,3,4), (1,6,5,7,8,9,0,4,2,3), (1,6,5,7,9,0,8,2,3,4), (1,6,5,8,0,9,7,2,3,4), (1,6,5,8,7,0,9,2,3,4),
    (1,6,5,8,9,0,3,2,7,4), (1,6,5,8,9,0,4,2,3,7), (1,6,5,8,9,0,7,2,3,4), (1,6,5,8,9,0,7,2,4,3), (1,6,5,8,9,0,7,3,2,4), (1,6,5,8,9,0,7,4,3,2),
    (1,6,5,8,9,7,0,2,3,4), (1,6,5,9,8,0,7,2,3,4), (1,6,7,0,8,9,5,2,3,4), (1,6,7,0,9,8,2,5,3,4), (1,6,7,0,9,8,3,2,5,4), (1,6,7,0,9,8,4,2,3,5),
    (1,6,7,0,9,8,5,2,3,4), (1,6,7,0,9,8,5,2,4,3), (1,6,7,0,9,8,5,3,2,4), (1,6,7,0,9,8,5,4,3,2), (1,6,7,2,9,0,8,5,3,4), (1,6,7,4,9,0,8,2,3,5),
    (1,6,7,5,0,9,8,2,3,4), (1,6,7,5,8,0,9,2,3,4), (1,6,7,5,9,0,4,2,3,8), (1,6,7,5,9,0,8,2,3,4), (1,6,7,5,9,0,8,2,4,3), (1,6,7,5,9,0,8,3,2,4),
    (1,6,7,5,9,0,8,4,3,2), (1,6,7,5,9,8,0,2,3,4), (1,6,7,8,0,9,2,5,3,4), (1,6,7,8,0,9,3,2,5,4), (1,6,7,8,0,9,4,2,3,5), (1,6,7,8,0,9,5,2,3,4),
    (1,6,7,8,0,9,5,2,4,3), (1,6,7,8,0,9,5,3,2,4), (1,6,7,8,0,9,5,4,3,2), (1,6,7,8,2,0,9,5,3,4), (1,6,7,8,3,0,9,2,5,4), (1,6,7,8,5,0,2,9,3,4),
    (1,6,7,8,9,0,2,3,5,4), (1,6,7,8,9,0,2,4,3,5), (1,6,7,8,9,0,2,5,3,4), (1,6,7,8,9,0,2,5,4,3), (1,6,7,8,9,0,3,2,4,5), (1,6,7,8,9,0,3,2,5,4),
    (1,6,7,8,9,0,3,5,2,4), (1,6,7,8,9,0,4,2,3,5), (1,6,7,8,9,0,4,2,5,3), (1,6,7,8,9,0,4,3,2,5), (1,6,7,8,9,0,4,5,3,2), (1,6,7,8,9,0,5,2,3,4),
    (1,6,7,8,9,0,5,2,4,3), (1,6,7,8,9,0,5,3,2,4), (1,6,7,8,9,0,5,3,4,2), (1,6,7,8,9,0,5,4,2,3), (1,6,7,8,9,0,5,4,3,2), (1,6,7,8,9,2,0,5,3,4),
    (1,6,7,8,9,3,0,2,5,4), (1,6,7,8,9,4,0,2,3,5), (1,6,7,9,0,8,5,2,3,4), (1,6,7,9,8,0,2,5,3,4), (1,6,7,9,8,0,3,2,5,4), (1,6,7,9,8,0,4,2,3,5),
    (1,6,7,9,8,0,5,2,3,4), (1,6,7,9,8,0,5,2,4,3), (1,6,7,9,8,0,5,3,2,4), (1,6,7,9,8,0,5,4,3,2), (1,6,8,0,9,7,5,2,3,4), (1,6,8,7,0,9,5,2,3,4),
    (1,6,8,7,9,0,2,5,3,4), (1,6,8,7,9,0,3,2,5,4), (1,6,8,7,9,0,4,2,3,5), (1,6,8,7,9,0,5,2,3,4), (1,6,8,7,9,0,5,2,4,3), (1,6,8,7,9,0,5,3,2,4),
    (1,6,8,7,9,0,5,4,3,2), (1,6,8,9,0,7,2,3,4,5), (1,6,8,9,7,0,5,2,3,4), (1,6,9,7,8,0,5,2,3,4), (1,6,9,8,0,7,5,2,3,4), (1,6,9,8,7,0,2,5,3,4),
    (1,6,9,8,7,0,3,2,5,4), (1,6,9,8,7,0,4,2,3,5), (1,6,9,8,7,0,5,2,3,4), (1,6,9,8,7,0,5,2,4,3), (1,6,9,8,7,0,5,3,2,4), (1,6,9,8,7,0,5,4,3,2),
    (1,7,0,9,8,6,2,3,4,5), (1,7,6,0,9,8,5,2,3,4), (1,7,6,5,8,9,0,4,2,3), (1,7,6,5,9,0,8,2,3,4), (1,7,6,8,0,9,5,2,3,4), (1,7,6,8,9,0,2,5,3,4),
    (1,7,6,8,9,0,3,2,5,4), (1,7,6,8,9,0,4,2,3,5), (1,7,6,8,9,0,5,2,3,4), (1,7,6,8,9,0,5,2,4,3), (1,7,6,8,9,0,5,3,2,4), (1,7,6,8,9,0,5,4,3,2),
    (1,7,6,9,0,8,2,3,4,5), (1,7,6,9,8,0,5,2,3,4), (1,7,8,0,9,6,2,3,4,5), (1,7,8,6,0,9,2,3,4,5), (1,7,8,6,9,0,5,2,3,4), (1,7,8,9,0,3,2,6,4,5),
    (1,7,8,9,0,4,2,3,6,5), (1,7,8,9,0,6,2,3,4,5), (1,7,8,9,0,6,2,4,3,5), (1,7,8,9,0,6,3,2,4,5), (1,7,8,9,0,6,4,3,2,5), (1,7,8,9,6,0,2,3,4,5),
    (1,7,9,8,6,0,5,2,3,4), (1,8,6,7,9,0,5,2,3,4), (1,8,7,6,0,9,5,2,3,4), (1,8,7,6,9,0,2,5,3,4), (1,8,7,6,9,0,3,2,5,4), (1,8,7,6,9,0,4,2,3,5),
    (1,8,7,6,9,0,5,2,3,4), (1,8,7,6,9,0,5,2,4,3), (1,8,7,6,9,0,5,3,2,4), (1,8,7,6,9,0,5,4,3,2), (1,8,7,9,6,0,5,2,3,4), (1,9,6,8,7,0,5,2,3,4),
    (1,9,7,6,8,0,5,2,3,4), (1,9,7,8,6,0,2,5,3,4), (1,9,7,8,6,0,3,2,5,4), (1,9,7,8,6,0,4,2,3,5), (1,9,7,8,6,0,5,2,3,4), (1,9,7,8,6,0,5,2,4,3),
    (1,9,7,8,6,0,5,3,2,4), (1,9,7,8,6,0,5,4,3,2), (1,9,8,7,6,0,5,2,3,4), (2,0,6,7,8,9,5,1,4,3), (2,0,6,8,9,7,1,5,3,4), (2,0,7,6,9,8,1,5,3,4),
    (2,0,7,8,6,9,1,5,3,4), (2,3,6,7,8,9,0,1,5,4), (2,3,7,8,9,0,1,6,5,4), (2,4,5,6,7,8,9,0,1,3), (2,4,6,7,8,9,0,1,3,5), (2,4,6,7,8,9,0,1,5,3),
    (2,4,7,8,9,0,1,6,3,5), (2,5,0,8,9,7,1,6,3,4), (2,5,1,7,8,9,0,6,4,3), (2,5,4,7,8,9,0,1,6,3), (2,5,6,7,0,9,8,1,4,3), (2,5,6,7,8,0,9,1,3,4),
    (2,5,6,7,8,0,9,1,4,3), (2,5,6,7,8,1,0,9,4,3), (2,5,6,7,8,9,0,1,3,4), (2,5,6,7,8,9,0,1,4,3), (2,5,6,7,8,9,0,3,1,4), (2,5,6,7,8,9,0,4,1,3),
    (2,5,6,7,8,9,1,0,3,4), (2,5,6,7,8,9,1,0,4,3), (2,5,6,7,9,8,0,1,3,4), (2,5,6,7,9,8,0,1,4,3), (2,5,6,8,7,9,0,1,3,4), (2,5,6,8,7,9,0,1,4,3),
    (2,5,6,9,8,7,0,1,4,3), (2,5,7,0,9,8,1,6,3,4), (2,5,7,6,8,9,0,1,3,4), (2,5,7,6,8,9,0,1,4,3), (2,5,7,8,0,9,1,6,3,4), (2,5,7,8,1,0,9,6,3,4),
    (2,5,7,8,6,0,1,9,3,4), (2,5,7,8,9,0,1,3,6,4), (2,5,7,8,9,0,1,4,3,6), (2,5,7,8,9,0,1,6,3,4), (2,5,7,8,9,0,1,6,4,3), (2,5,7,8,9,1,0,6,3,4),
    (2,5,7,9,8,0,1,6,3,4), (2,5,8,7,9,0,1,6,3,4), (2,5,9,8,7,0,1,6,3,4), (2,6,0,7,9,8,1,5,3,4), (2,6,0,8,7,9,1,5,3,4), (2,6,0,8,9,7,1,3,5,4),
    (2,6,0,8,9,7,1,4,3,5), (2,6,0,8,9,7,1,5,3,4), (2,6,0,8,9,7,1,5,4,3), (2,6,1,7,9,0,8,5,3,4), (2,6,1,8,7,0,9,5,3,4), (2,6,5,7,8,9,0,1,3,4),
    (2,6,5,7,8,9,0,1,4,3), (2,6,5,8,7,0,1,9,3,4), (2,6,5,8,9,0,1,3,7,4), (2,6,5,8,9,0,1,4,3,7), (2,6,5,8,9,7,1,0,3,4), (2,6,7,0,8,9,1,5,3,4),
    (2,6,7,0,9,1,8,5,3,4), (2,6,7,0,9,8,1,3,5,4), (2,6,7,0,9,8,1,4,3,5), (2,6,7,0,9,8,1,5,3,4), (2,6,7,0,9,8,1,5,4,3), (2,6,7,0,9,8,5,1,3,4),
    (2,6,7,1,0,9,8,5,3,4), (2,6,7,1,8,0,9,5,3,4), (2,6,7,1,9,0,8,3,5,4), (2,6,7,1,9,0,8,4,3,5), (2,6,7,1,9,0,8,5,3,4), (2,6,7,1,9,0,8,5,4,3),
    (2,6,7,1,9,8,0,5,3,4), (2,6,7,5,9,0,1,4,3,8), (2,6,7,8,0,1,9,5,3,4), (2,6,7,8,0,9,1,3,5,4), (2,6,7,8,0,9,1,4,3,5), (2,6,7,8,0,9,1,5,3,4),
    (2,6,7,8,0,9,1,5,4,3), (2,6,7,8,0,9,5,1,3,4), (2,6,7,8,1,0,9,3,5,4), (2,6,7,8,1,0,9,4,3,5), (2,6,7,8,1,0,9,5,3,4), (2,6,7,8,1,0,9,5,4,3),
    (2,6,7,8,1,9,0,5,3,4), (2,6,7,8,3,0,1,9,5,4), (2,6,7,8,9,0,1,3,4,5), (2,6,7,8,9,0,1,3,5,4), (2,6,7,8,9,0,1,4,3,5), (2,6,7,8,9,0,1,4,5,3),
    (2,6,7,8,9,0,1,5,3,4), (2,6,7,8,9,0,1,5,4,3), (2,6,7,8,9,0,3,1,5,4), (2,6,7,8,9,0,4,1,3,5), (2,6,7,8,9,0,5,1,3,4), (2,6,7,8,9,0,5,1,4,3),
    (2,6,7,8,9,0,5,3,1,4), (2,6,7,8,9,1,0,3,5,4), (2,6,7,8,9,1,0,4,3,5), (2,6,7,8,9,1,0,5,3,4), (2,6,7,8,9,1,0,5,4,3), (2,6,7,8,9,1,5,0,3,4),
    (2,6,7,8,9,3,1,0,5,4), (2,6,7,8,9,4,1,0,3,5), (2,6,7,9,0,8,1,5,3,4), (2,6,7,9,1,0,8,5,3,4), (2,6,7,9,8,0,1,3,5,4), (2,6,7,9,8,0,1,4,3,5),
    (2,6,7,9,8,0,1,5,3,4), (2,6,7,9,8,0,1,5,4,3), (2,6,7,9,8,0,5,1,3,4), (2,6,7,9,8,1,0,5,3,4), (2,6,8,7,0,9,1,5,3,4), (2,6,8,7,1,0,9,5,3,4),
    (2,6,8,7,9,0,1,3,5,4), (2,6,8,7,9,0,1,4,3,5), (2,6,8,7,9,0,1,5,3,4), (2,6,8,7,9,0,1,5,4,3), (2,6,8,7,9,0,5,1,3,4), (2,6,8,7,9,1,0,5,3,4),
    (2,6,8,9,7,0,1,5,3,4), (2,6,9,7,8,0,1,5,3,4), (2,6,9,8,7,0,1,3,5,4), (2,6,9,8,7,0,1,4,3,5), (2,6,9,8,7,0,1,5,3,4), (2,6,9,8,7,0,1,5,4,3),
    (2,6,9,8,7,0,5,1,3,4), (2,6,9,8,7,1,0,5,3,4), (2,7,5,8,9,0,1,6,3,4), (2,7,6,0,9,8,1,5,3,4), (2,7,6,1,9,0,8,5,3,4), (2,7,6,8,0,9,1,5,3,4),
    (2,7,6,8,1,0,9,5,3,4), (2,7,6,8,9,0,1,3,5,4), (2,7,6,8,9,0,1,4,3,5), (2,7,6,8,9,0,1,5,3,4), (2,7,6,8,9,0,1,5,4,3), (2,7,6,8,9,0,5,1,3,4),
    (2,7,6,8,9,1,0,5,3,4), (2,7,6,9,0,1,8,3,4,5), (2,7,6,9,8,0,1,5,3,4), (2,7,8,6,0,1,9,3,4,5), (2,7,8,6,9,0,1,5,3,4), (2,7,8,9,0,1,3,6,4,5),
    (2,7,8,9,0,1,4,3,6,5), (2,7,8,9,0,1,5,3,4,6), (2,8,6,7,9,0,1,5,3,4), (2,8,7,6,0,9,1,5,3,4), (2,8,7,6,1,0,9,5,3,4), (2,8,7,6,9,0,1,3,5,4),
    (2,8,7,6,9,0,1,4,3,5), (2,8,7,6,9,0,1,5,3,4), (2,8,7,6,9,0,1,5,4,3), (2,8,7,6,9,0,5,1,3,4), (2,8,7,6,9,1,0,5,3,4), (2,9,6,8,7,0,1,5,3,4),
    (2,9,7,6,8,0,1,5,3,4), (3,0,6,7,8,9,5,1,2,4), (3,0,7,6,9,8,1,2,5,4), (3,0,7,8,9,2,1,6,5,4), (3,0,8,9,7,1,2,6,4,5), (3,4,5,6,7,8,9,0,1,2),
    (3,4,5,7,8,9,0,1,2,6), (3,4,6,7,8,0,9,1,2,5), (3,4,6,7,8,9,0,1,2,5), (3,4,6,7,8,9,0,2,1,5), (3,4,6,7,8,9,1,0,2,5), (3,4,6,7,9,8,0,1,2,5),
    (3,4,6,8,7,9,0,1,2,5), (3,4,7,6,8,9,0,1,2,5), (3,4,7,8,9,0,1,2,6,5), (3,5,1,7,8,9,0,6,2,4), (3,5,6,2,8,9,0,1,7,4), (3,5,6,7,8,0,9,1,2,4),
    (3,5,6,7,8,0,9,2,1,4), (3,5,6,7,8,9,0,1,2,4), (3,5,6,7,8,9,0,2,1,4), (3,5,6,7,8,9,1,0,2,4), (3,5,6,7,9,8,0,1,2,4), (3,5,6,7,9,8,0,2,1,4),
    (3,5,6,7,9,8,1,0,2,4), (3,5,6,8,7,0,9,1,2,4), (3,5,6,8,7,9,1,0,2,4), (3,5,6,8,9,0,1,2,7,4), (3,5,7,0,9,8,1,2,6,4), (3,5,7,8,0,9,1,2,6,4),
    (3,5,7,8,1,0,9,2,6,4), (3,5,7,8,9,0,1,2,4,6), (3,5,7,8,9,0,1,2,6,4), (3,5,7,8,9,0,1,6,2,4), (3,5,7,8,9,0,2,1,6,4), (3,5,7,8,9,1,0,2,6,4),
    (3,5,7,8,9,2,1,0,6,4), (3,5,7,9,8,0,1,2,6,4), (3,5,8,7,9,0,1,2,6,4), (3,5,9,8,7,0,1,2,6,4), (3,6,0,7,9,8,1,2,5,4), (3,6,1,8,7,0,9,2,5,4),
    (3,6,1,8,9,0,5,2,7,4), (3,6,5,0,9,8,1,2,7,4), (3,6,5,8,0,9,1,2,7,4), (3,6,5,8,9,0,1,2,4,7), (3,6,5,8,9,0,1,2,7,4), (3,6,5,8,9,0,2,1,7,4),
    (3,6,5,8,9,1,0,2,7,4), (3,6,5,9,8,0,1,2,7,4), (3,6,7,0,8,9,1,2,5,4), (3,6,7,0,9,8,1,2,4,5), (3,6,7,0,9,8,1,2,5,4), (3,6,7,0,9,8,2,1,5,4),
    (3,6,7,1,8,0,9,2,5,4), (3,6,7,8,0,1,9,2,5,4), (3,6,7,8,0,9,1,2,4,5), (3,6,7,8,0,9,1,2,5,4), (3,6,7,8,0,9,1,5,2,4), (3,6,7,8,0,9,2,1,5,4),
    (3,6,7,8,1,0,9,2,4,5), (3,6,7,8,1,0,9,2,5,4), (3,6,7,8,1,0,9,5,2,4), (3,6,7,8,1,9,0,2,5,4), (3,6,7,8,2,9,1,0,5,4), (3,6,7,8,9,0,1,2,4,5),
    (3,6,7,8,9,0,1,2,5,4), (3,6,7,8,9,0,1,4,2,5), (3,6,7,8,9,0,1,5,2,4), (3,6,7,8,9,0,2,1,4,5), (3,6,7,8,9,0,2,1,5,4), (3,6,7,8,9,0,4,2,1,5),
    (3,6,7,8,9,0,5,1,2,4), (3,6,7,8,9,1,0,2,4,5), (3,6,7,8,9,1,0,2,5,4), (3,6,7,8,9,1,0,5,2,4), (3,6,7,8,9,1,2,0,5,4), (3,6,7,8,9,2,0,1,5,4),
    (3,6,7,8,9,2,1,0,4,5), (3,6,7,8,9,2,1,0,5,4), (3,6,7,9,8,0,1,2,4,5), (3,6,7,9,8,0,1,2,5,4), (3,6,7,9,8,0,1,5,2,4), (3,6,7,9,8,0,2,1,5,4),
    (3,6,7,9,8,1,0,2,5,4), (3,6,7,9,8,2,1,0,5,4), (3,6,8,7,0,9,1,2,5,4), (3,6,8,7,1,0,9,2,5,4), (3,6,8,7,9,0,1,2,4,5), (3,6,8,7,9,0,1,2,5,4),
    (3,6,8,7,9,0,1,5,2,4), (3,6,8,7,9,0,2,1,5,4), (3,6,8,7,9,1,0,2,5,4), (3,6,8,7,9,2,1,0,5,4), (3,6,9,7,8,0,1,2,5,4), (3,6,9,8,7,1,0,2,5,4),
    (3,6,9,8,7,2,1,0,5,4), (3,7,0,9,8,1,2,6,4,5), (3,7,1,9,0,8,2,6,4,5), (3,7,6,8,0,9,1,2,5,4), (3,7,6,8,9,0,1,2,4,5), (3,7,6,8,9,0,1,2,5,4),
    (3,7,6,8,9,0,1,5,2,4), (3,7,6,8,9,0,2,1,5,4), (3,7,6,8,9,1,0,2,5,4), (3,7,6,8,9,2,1,0,5,4), (3,7,6,9,8,0,1,2,5,4), (3,7,8,0,9,1,2,6,4,5),
    (3,7,8,1,0,9,2,6,4,5), (3,7,8,9,0,1,2,4,5,6), (3,7,8,9,0,1,2,4,6,5), (3,7,8,9,0,1,2,5,4,6), (3,7,8,9,0,1,2,5,6,4), (3,7,8,9,0,1,2,6,4,5),
    (3,7,8,9,0,1,2,6,5,4), (3,7,8,9,0,2,1,6,4,5), (3,7,8,9,1,0,2,6,4,5), (3,7,8,9,2,1,0,6,4,5), (3,7,9,8,0,1,2,6,4,5), (3,8,6,7,9,0,1,2,5,4),
    (3,8,7,2,9,0,1,6,5,4), (3,8,7,9,0,1,2,6,4,5), (3,9,7,8,2,0,1,6,5,4), (3,9,8,7,0,1,2,6,4,5), (4,0,6,7,8,9,1,5,2,3), (4,0,6,7,8,9,2,1,5,3),
    (4,0,6,7,8,9,3,1,2,5), (4,0,6,7,8,9,5,1,2,3), (4,0,7,8,9,2,1,6,3,5), (4,0,7,8,9,3,1,2,6,5), (4,5,0,7,8,9,1,6,2,3), (4,5,0,7,8,9,2,1,6,3),
    (4,5,0,7,8,9,3,1,2,6), (4,5,6,7,8,9,0,1,2,3), (4,5,6,8,9,0,1,2,3,7), (4,5,7,8,0,9,1,2,3,6), (4,5,7,8,9,0,1,2,3,6), (4,5,7,8,9,0,1,3,2,6),
    (4,5,7,8,9,0,2,1,3,6), (4,5,7,8,9,1,0,2,3,6), (4,5,7,9,8,0,1,2,3,6), (4,5,8,7,9,0,1,2,3,6), (4,6,0,8,9,3,1,2,7,5), (4,6,1,8,9,0,3,2,7,5),
    (4,6,1,8,9,0,5,2,3,7), (4,6,7,1,9,0,5,2,3,8), (4,6,7,2,9,0,1,5,3,8), (4,6,7,8,0,9,1,2,3,5), (4,6,7,8,0,9,1,3,2,5), (4,6,7,8,0,9,2,1,3,5),
    (4,6,7,8,9,0,1,2,3,5), (4,6,7,8,9,0,1,3,2,5), (4,6,7,8,9,0,2,1,3,5), (4,6,7,8,9,1,0,2,3,5), (4,6,7,8,9,1,0,3,2,5), (4,6,7,9,8,0,1,3,2,5),
    (4,6,7,9,8,0,2,1,3,5), (4,6,8,9,0,1,2,3,5,7), (4,6,8,9,0,1,2,3,7,5), (4,6,9,8,3,0,1,2,7,5), (4,7,0,9,8,1,2,3,6,5), (4,7,8,0,9,1,2,3,5,6),
    (4,7,8,0,9,1,2,3,6,5), (4,7,8,1,0,9,2,3,6,5), (4,7,8,9,0,1,2,3,5,6), (4,7,8,9,0,1,2,3,6,5), (4,7,8,9,0,1,2,5,3,6), (4,7,8,9,0,1,2,6,3,5),
    (4,7,8,9,0,1,3,2,5,6), (4,7,8,9,0,1,3,2,6,5), (4,7,8,9,0,2,1,3,5,6), (4,7,8,9,0,2,1,3,6,5), (4,7,8,9,0,3,2,1,6,5), (4,7,8,9,1,0,2,3,5,6),
    (4,7,8,9,1,0,2,3,6,5), (4,7,9,8,0,1,2,3,5,6), (4,7,9,8,0,1,2,3,6,5), (4,8,7,2,9,0,1,6,3,5), (4,8,7,9,0,1,2,3,5,6), (4,8,7,9,0,1,2,3,6,5),
    (4,9,7,8,2,0,1,6,3,5), (4,9,7,8,3,0,1,2,6,5), (5,0,7,8,9,1,2,6,3,4), (5,0,7,8,9,1,3,2,6,4), (5,0,7,8,9,1,4,2,3,6), (5,0,7,8,9,2,1,3,6,4),
    (5,0,7,8,9,2,1,4,3,6), (5,0,7,8,9,2,1,6,3,4), (5,0,7,8,9,3,1,2,4,6), (5,0,7,8,9,3,1,2,6,4), (5,6,0,8,9,1,4,2,3,7), (5,6,0,8,9,2,1,3,7,4),
    (5,6,0,8,9,2,1,4,3,7), (5,6,7,0,9,3,1,2,4,8), (5,6,7,8,9,0,1,2,3,4), (5,6,7,9,0,1,2,3,4,8), (5,6,7,9,3,0,1,2,4,8), (5,6,8,0,9,1,2,3,4,7),
    (5,6,8,9,0,1,2,3,4,7), (5,6,8,9,0,1,2,4,3,7), (5,6,8,9,0,1,3,2,4,7), (5,6,8,9,0,2,1,3,4,7), (5,6,8,9,1,0,2,3,4,7), (5,6,9,8,0,1,2,3,4,7),
    (5,6,9,8,2,0,1,4,3,7), (5,7,8,0,9,1,2,3,4,6), (5,7,8,0,9,1,2,4,3,6), (5,7,8,0,9,1,3,2,4,6), (5,7,8,9,0,1,2,3,4,6), (5,7,8,9,0,1,2,4,3,6),
    (5,7,8,9,0,1,3,2,4,6), (5,7,8,9,0,2,1,4,3,6), (5,7,8,9,1,0,2,3,4,6), (5,7,8,9,1,0,2,4,3,6), (5,7,8,9,1,0,3,2,4,6), (6,7,8,9,0,1,2,3,4,5),
    (6,8,9,0,1,2,3,4,5,7), (7,8,9,0,1,2,3,4,5,6),
)


def build_linear_ball(n):
    id_n = tuple(range(n))
    words = {id_n: ()}
    q = deque([id_n])
    while q:
        cur = q.popleft()
        w = words[cur]
        for st in range(n - 3):
            for direction in (1, -1):
                u = cur[st:st + 4]
                win = u[direction:] + u[:direction]
                ch = cur[:st] + win + cur[st + 4:]
                if ch not in words:
                    words[ch] = (-direction * (st + 1),) + w
                    q.append(ch)
    return words


def verify_step1_algebra_and_burnside():
    words6 = build_linear_ball(6)
    assert len(words6) == 720

    comp = [[0] * 6 for _ in range(6)]
    inv6 = [0] * 6
    H = [[0] * 6 for _ in range(6)]
    H_words = [[() for _ in range(6)] for _ in range(6)]
    for a in range(6):
        for b in range(6):
            comp[a][b] = UNITS.index(tuple(UNITS[a][UNITS[b][i]] for i in range(3)))
            if comp[a][b] == 0:
                inv6[a] = b
            dst = tuple([3 + v for v in UNITS[b]] + list(UNITS[a]))
            H[a][b] = len(words6[dst]) - 3
            H_words[a][b] = words6[dst]
            assert apply_circle_word(dst, H_words[a][b]) == tuple(range(6))

    expected_H = (
        (0, 1, 1, 2, 2, 3),
        (1, 2, 2, 1, 1, 2),
        (1, 2, 2, 1, 1, 2),
        (2, 1, 1, 2, 2, 3),
        (2, 1, 1, 2, 2, 3),
        (3, 2, 2, 3, 3, 2),
    )
    for a in range(6):
        for b in range(6):
            assert H[a][b] == expected_H[a][b]

    members4 = ((0,), (1, 2), (3, 4), (5,))
    H4 = [[0] * 4 for _ in range(4)]
    pm4 = [[0] * 4 for _ in range(4)]
    for a in range(6):
        for b in range(6):
            H4[CLS_OF[a]][CLS_OF[b]] = H[a][b]
            pm4[CLS_OF[a]][CLS_OF[b]] |= 1 << CLS_OF[comp[a][b]]
    for ca in range(4):
        for cb in range(4):
            for cc in range(4):
                if (pm4[ca][cb] >> cc) & 1:
                    for target in members4[cc]:
                        assert any(comp[x][y] == target for x in members4[ca] for y in members4[cb])

    # Exact 6-site two-part tiles (with relaxed Dijkstra queue) & cut-preserving 6-site tiles
    tile2_dict = {}
    cut2_dict = {}
    id6 = tuple(range(6))
    for b in range(3):
        off = 3 * b
        back_words = {id6: ()}
        q = deque([id6])
        while q:
            cur = q.popleft()
            bw = back_words[cur]
            for pos in range(1, 4):
                for sgn in (1, -1):
                    mv = sgn * pos
                    smv = ((off + pos - 1) % 6 + 1) * (-sgn)
                    nxt = apply_circle_word(cur, (smv,))
                    if nxt not in back_words:
                        back_words[nxt] = (mv,) + bw
                        q.append(nxt)
        tot_tiles = {p: ((), bw) for p, bw in back_words.items()}
        q2 = [(len(bw), p) for p, bw in back_words.items()]
        heapify(q2)
        while q2:
            length, cur = heappop(q2)
            fw, bw = tot_tiles[cur]
            if length != len(fw) + len(bw):
                continue
            for pos in range(1, 4):
                for sgn in (1, -1):
                    mv = sgn * pos
                    prev = apply_circle_word(cur, (-mv,))
                    current = tot_tiles.get(prev)
                    if current is None or length + 1 < len(current[0]) + len(current[1]):
                        tot_tiles[prev] = ((mv,) + fw, bw)
                        heappush(q2, (length + 1, prev))
        for vc, s2 in enumerate(((0, 1), (1, 0))):
            for u0 in range(6):
                for u1 in range(6):
                    sig = tuple([3 * s2[0] + v for v in UNITS[u0]] + [3 * s2[1] + v for v in UNITS[u1]])
                    st = tuple((v + off) % 6 for v in sig)
                    fw, bw = tot_tiles[st]
                    tl = (sig, off, fw, bw)
                    check_tile(tl)
                    tile2_dict[(vc, b, u0, u1)] = tl

        d_lin = {(id6, 3, 3): ()}
        ql = deque([(id6, 3, 3)])
        while ql:
            cur, la, ra = ql.popleft()
            w = d_lin[(cur, la, ra)]
            for pos in range(1, 4):
                for sgn in (1, -1):
                    mv = sgn * pos
                    nla, nra = step_cut(6, la, -1, mv), step_cut(6, ra, 1, mv)
                    if 0 <= nla <= 3 and 3 <= nra <= 6:
                        nxt = apply_circle_word(cur, (mv,))
                        if (nxt, nla, nra) not in d_lin:
                            d_lin[(nxt, nla, nra)] = w + (mv,)
                            ql.append((nxt, nla, nra))
        by_perm = {}
        for (p, la, ra), w in d_lin.items():
            by_perm.setdefault(p, []).append((la, ra, w))
        for vc, s2 in enumerate(((0, 1), (1, 0))):
            for u0 in range(6):
                for u1 in range(6):
                    sig = tuple([3 * s2[0] + v for v in UNITS[u0]] + [3 * s2[1] + v for v in UNITS[u1]])
                    st = tuple((v + off) % 6 for v in sig)
                    best_tl = None
                    for fp, flist in by_perm.items():
                        remp = [st[fp[i]] for i in range(6)]
                        rel_rem = tuple((remp[(off + j) % 6] - off) % 6 for j in range(6))
                        blist = by_perm.get(rel_rem)
                        if not blist:
                            continue
                        for la, ra, fw in flist:
                            if best_tl is not None and len(fw) >= len(best_tl[2]) + len(best_tl[3]):
                                continue
                            for lc, rc, bw_inv in blist:
                                if best_tl is not None and len(fw) + len(bw_inv) >= len(best_tl[2]) + len(best_tl[3]):
                                    continue
                                if ra <= off + lc and la >= off - 6 + rc:
                                    best_tl = (sig, off, fw, undo_word(bw_inv))
                    if best_tl is not None:
                        check_tile(best_tl)
                        assert common_cut(best_tl, 3)
                        cut2_dict[(vc, b, u0, u1)] = best_tl

    # Burnside orbit count for S_10 under C_10 conjugation:
    m = 10
    burnside = sum((m // math.gcd(i, m)) ** math.gcd(i, m) * math.factorial(math.gcd(i, m)) for i in range(m)) // m
    assert burnside == 363288
    assert math.factorial(10) * (6 ** 10) == 219419659468800
    print(f"[1/5] Verified 6-site H table, 4-class quotient algebra, {len(tile2_dict)} exact + {len(cut2_dict)} cut-preserving 6-site tiles,")
    print(f"      and Burnside cyclic orbit count = {burnside:,} (|S_3 \\wr S_10| = 219,419,659,468,800).")
    return comp, inv6, H, H_words, tile2_dict, cut2_dict


def load_and_verify_certificates(cert_path):
    seeds = []
    lookup = {}
    cut_hosts = {}
    k4_total = 0
    with open(cert_path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(x) for x in s.split()]
            n, e, lf, lb = vals[:4]
            assert len(vals) == 4 + n + lf + lb
            sig = tuple(vals[4:4 + n])
            fw = tuple(vals[4 + n:4 + n + lf])
            bw = tuple(vals[4 + n + lf:])
            st = (sig, e, fw, bw)
            seeds.append(st)
            for eq in klein4_equivalents(st):
                k4_total += 1
                esig, ee, efw, ebw = eq
                k = len(esig) // 3
                b = ee // 3
                v = tuple(esig[3 * i] // 3 for i in range(k))
                u = tuple(UNITS.index(tuple(esig[3 * i + r] % 3 for r in range(3))) for i in range(k))
                cur = lookup.get((v, b, u))
                if cur is None or len(efw) + len(ebw) < len(cur[2]) + len(cur[3]):
                    lookup[(v, b, u)] = eq
                cmask = 0
                for d in range(1, k):
                    if common_cut(eq, 3 * d):
                        cmask |= 1 << d
                if cmask:
                    cut_hosts.setdefault((v, b, u), []).append((cmask, eq))
    print(f"[2/5] Physically replayed all {len(seeds):,} SeedTiles ({k4_total:,} Klein-4 images) from {cert_path.name}.")
    return seeds, lookup, cut_hosts


def min_cover_cost_py(adj, m, active_mask):
    acts = [i for i in range(m) if (active_mask >> i) & 1]
    inacts = [i for i in range(m) if not ((active_mask >> i) & 1)]
    k = len(acts)
    if k == 0:
        return 0
    sub_adj = [0] * k
    for a in range(k):
        for b in range(k):
            if (adj[acts[a]] >> acts[b]) & 1:
                sub_adj[a] |= 1 << b
    inf = 999
    n = 1 << k
    gadget = [inf] * n
    reach = [[0] * k for _ in range(n)]
    for a in range(k):
        gadget[1 << a] = 3 if adj[acts[a]] else 5
        reach[1 << a][a] = 1 << a
    for mask in range(1, n):
        rem_all = (n - 1) ^ mask
        for u in range(k):
            ends = reach[mask][u]
            if not ends:
                continue
            rem = rem_all
            while rem:
                lsb = rem & -rem
                v = lsb.bit_length() - 1
                rem ^= lsb
                if ends & sub_adj[v]:
                    reach[mask | (1 << v)][u] |= 1 << v
    for mask in range(1, n):
        ln = mask.bit_count()
        if ln == 2:
            u = (mask & -mask).bit_length() - 1
            v = ((mask ^ (1 << u)) & -(mask ^ (1 << u))).bit_length() - 1
            if (sub_adj[u] >> v) & 1:
                gadget[mask] = 3
        elif ln >= 3:
            u0 = (mask & -mask).bit_length() - 1
            if reach[mask][u0] & sub_adj[u0]:
                gadget[mask] = ln + 1
            elif any(reach[mask][u] for u in range(k) if (mask >> u) & 1):
                gadget[mask] = ln + 2
    dp = [inf] * n
    dp[0] = 0
    for mask in range(1, n):
        lsb = mask & -mask
        best = inf
        sub = mask
        while sub:
            if (sub & lsb) and gadget[sub] < inf:
                val = gadget[sub] + dp[mask ^ sub]
                if val < best:
                    best = val
            sub = (sub - 1) & mask
        dp[mask] = best
    for x in inacts:
        nbrs = [a for a in range(k) if (adj[x] >> acts[a]) & 1]
        if len(nbrs) < 2:
            continue
        nxt = dp[:]
        for i in range(len(nbrs)):
            for j in range(i + 1, len(nbrs)):
                pm = (1 << nbrs[i]) | (1 << nbrs[j])
                for mask in range(pm, n):
                    if (mask & pm) == pm and dp[mask ^ pm] + 4 < nxt[mask]:
                        nxt[mask] = dp[mask ^ pm] + 4
        dp = nxt
    return dp[n - 1]


def canon_sym(y):
    m = len(y)
    best = tuple(y)
    inv = [0] * m
    for i, v in enumerate(y):
        inv[v] = i
    for base in (y, inv):
        for r in (0, 1):
            b = tuple(m - 1 - base[m - 1 - i] if r else base[i] for i in range(m))
            for s in range(m):
                c = tuple((b[(s + i) % m] - s) % m for i in range(m))
                if c < best:
                    best = c
    return best


def verify_step3_stage4_and_symmetry_transfer():
    m, B = 10, 76
    assert len(ORBITS_758) == 758 and len(set(ORBITS_758)) == 758

    def get_adj(w):
        adj = [0] * m
        edges = 0
        for i in range(m):
            for j in range(i + 1, m):
                if w[i] > w[j] or w[j] > w[i] + m:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
                    edges += 1
        return edges, adj

    cov_memo = {}

    def fast_cov(adj, active_mask):
        key = (tuple(adj), active_mask)
        res = cov_memo.get(key)
        if res is None:
            res = min_cover_cost_py(adj, m, active_mask)
            cov_memo[key] = res
        return res

    def clears_stage4(y, restore_ch):
        for p in range(m):
            origin = next((i for i in range(m) if (y[i] - p) % m != i), -1)
            if origin == -1:
                return True
            yr = [(y[(origin + i) % m] - origin) % m for i in range(m)]
            vr = [(yr[i] - p) % m for i in range(m)]
            F = [i for i in range(m) if vr[i] == i]
            if not F:
                continue
            rp = sum(1 for i in range(m) if vr[i] != i and vr[i] > i)
            mm = sum(1 << i for i in range(m) if vr[i] != i)
            fn_req = p - rp
            if not (0 <= fn_req <= len(F)):
                continue
            runs = []
            for idx in F:
                if not runs or idx != runs[-1][-1] + 1:
                    runs.append([idx])
                else:
                    runs[-1].append(idx)

            def gen_run(run, pos=0):
                if pos == len(run):
                    return [(0, 0, 0, ())]
                res = []
                i0 = run[pos]
                for fn, ch, act, wa in gen_run(run, pos + 1):
                    res.append((fn, ch, act | (1 << i0), wa + ((i0, i0 + p),)))
                    res.append((fn + 1, ch, act | (1 << i0), wa + ((i0, i0 + p - m),)))
                for L in range(2, len(run) - pos + 1):
                    d = run[pos]
                    bs = [L // 2] + ([(L + 1) // 2] if L % 2 == 1 else [])
                    for b in bs:
                        ch_L = (3 * b * (L - b) if restore_ch else 0) + (1 if L == 4 else 2)
                        extra_w = tuple(
                            [(d + r0, d + L - b + r0 + p - m) for r0 in range(b)]
                            + [(d + b + r0, d + r0 + p) for r0 in range(L - b)]
                        )
                        for fn, ch, act, wa in gen_run(run, pos + L):
                            res.append((fn + b, ch + ch_L, act, wa + extra_w))
                return res

            per_run = [gen_run(run) for run in runs]
            ws = [vr[i] + p - (m if vr[i] > i else 0) if vr[i] != i else 0 for i in range(m)]
            best = [999]

            def dfs(ri, fn, ch, act):
                if fn > fn_req or best[0] <= B or ch > B:
                    return
                if ri == len(runs):
                    if fn != fn_req:
                        return
                    edges, adj = get_adj(ws)
                    am = act | mm
                    min_lb = (am.bit_count() + 1) if am else 0
                    if 3 * edges + ch + min_lb > B:
                        return
                    val = 3 * edges + ch + fast_cov(adj, am)
                    if val < best[0]:
                        best[0] = val
                    return
                for ofn, och, oact, owa in per_run[ri]:
                    for ii, vw in owa:
                        ws[ii] = vw
                    dfs(ri + 1, fn + ofn, ch + och, act | oact)
                    if best[0] <= B:
                        return

            dfs(0, 0, 0, 0)
            if best[0] <= B:
                return True
        return False

    rem_omitted = []
    rem_restored = []
    orb_by_t = {}
    for y in ORBITS_758:
        for s in range(1, m):
            assert tuple((y[(s + i) % m] - s) % m for i in range(m)) >= y
        r = [(y[i] - i) % m for i in range(m)]
        qt = sum(r) // m
        hist = [r.count(v) for v in range(m)]
        cut = m - 1
        while cut > 0 and hist[cut] <= qt:
            qt -= hist[cut]
            cut -= 1
        t_orb = None
        for neg_idx in combinations([i for i in range(m) if r[i] == cut], qt):
            neg_set = set(neg_idx)
            w = [i + r[i] - (m if r[i] > cut or i in neg_set else 0) for i in range(m)]
            assert max(w[i] - i for i in range(m)) - min(w[i] - i for i in range(m)) == 10
            edges, adj = get_adj(w)
            t_orb = edges
            assert 3 * edges + fast_cov(adj, (1 << m) - 1) > B
            for s0 in range(m):
                for L1, c1 in ((2, 6), (3, 8)):
                    inact = sum(1 << ((s0 + rr) % m) for rr in range(L1))
                    if 3 * edges + c1 + (10 - L1 + 1) <= B:
                        assert 3 * edges + c1 + fast_cov(adj, ((1 << m) - 1) ^ inact) > B
        if not clears_stage4(y, False):
            rem_omitted.append(y)
        if not clears_stage4(y, True):
            rem_restored.append((y, t_orb))
            orb_by_t[t_orb] = orb_by_t.get(t_orb, 0) + 1

    assert len(rem_omitted) == 16
    assert len(rem_restored) == 451 and orb_by_t == {22: 368, 23: 78, 24: 5}

    reps190 = {}
    cls_by_t = {}
    u_test = (1, 3, 5, 2, 4, 0, 1, 3, 5, 2)
    for y, tv in rem_restored:
        c = canon_sym(y)
        if c not in reps190:
            reps190[c] = tv
            cls_by_t[tv] = cls_by_t.get(tv, 0) + 1
        # Verify physical 30-site symmetry transfer y -> c under C_2 x D_10 (order 40)
        y_inv = [0] * m
        for i, v in enumerate(y):
            y_inv[v] = i
        found = False
        for inv_f, base in ((0, y), (1, tuple(y_inv))):
            for refl_f in (0, 1):
                b = tuple(9 - base[9 - i] if refl_f else base[i] for i in range(m))
                for s in range(m):
                    img = tuple((b[(s + i) % m] - s) % m for i in range(m))
                    if img == c and not found:
                        found = True
                        x = [3 * y[i] + UNITS[u_test[i]][q] for i in range(m) for q in range(3)]
                        if inv_f:
                            x1 = [0] * 30
                            for j, vj in enumerate(x):
                                x1[vj] = j
                        else:
                            x1 = x[:]
                        x2 = [29 - x1[29 - j] for j in range(30)] if refl_f else x1[:]
                        xc = [(x2[(j + 3 * s) % 30] - 3 * s) % 30 for j in range(30)]
                        for i in range(m):
                            assert xc[3 * i] // 3 == c[i]
                            assert tuple(xc[3 * i + q] % 3 for q in range(3)) in UNITS
        assert found
    assert len(reps190) == 190 and cls_by_t == {22: 142, 23: 43, 24: 5}
    print("[3/5] Verified Stage 4 across all 758 Stage-2/3 cyclic orbits: 758 -> 16 (omitted 3*b*(L-b)) vs")
    print("      758 -> 451 cyclic orbits (368 + 78 + 5) -> 190 symmetry classes (142 + 43 + 5), with all 451 30-site transfers checked.")


def verify_step4_physical_30site_replays(comp, inv6, H, H_words, tile2_dict, cut2_dict, lookup, cut_hosts):
    # Build 9-site exact two-part tiles on demand for k=3 (fast local BFS cached by b in 0..3)
    tile3_cache = {}
    tile3_memo = {}

    def get_tile3(v, b, u):
        key3 = (v, b, u)
        if key3 in tile3_memo:
            return tile3_memo[key3]
        if b not in tile3_cache:
            off = 3 * b
            id9 = tuple(range(9))
            bw_map = {id9: ()}
            q = deque([id9])
            while q:
                cur = q.popleft()
                bw = bw_map[cur]
                for pos in range(1, 7):
                    for sgn in (1, -1):
                        mv = sgn * pos
                        smv = ((off + pos - 1) % 9 + 1) * (-sgn)
                        nxt = apply_circle_word(cur, (smv,))
                        if nxt not in bw_map:
                            bw_map[nxt] = (mv,) + bw
                            q.append(nxt)
            tile3_cache[b] = bw_map
        bw_map = tile3_cache[b]
        off = 3 * b
        sig = tuple(3 * v[i] + UNITS[u[i]][r] for i in range(3) for r in range(3))
        st = tuple((x + off) % 9 for x in sig)
        if st in bw_map and len(bw_map[st]) <= 7:
            tl = (sig, off, (), bw_map[st])
            check_tile(tl)
            tile3_memo[key3] = tl
            return tl
        fw_map = {st: ()}
        q = deque([st])
        best = (None, 99)
        if st in bw_map:
            best = ((sig, off, (), bw_map[st]), len(bw_map[st]))
        while q:
            cur = q.popleft()
            fw = fw_map[cur]
            if len(fw) + 1 >= best[1] or len(fw) >= 6:
                continue
            for pos in range(1, 7):
                for sgn in (1, -1):
                    mv = sgn * pos
                    nxt = apply_circle_word(cur, (mv,))
                    if nxt in bw_map and len(fw) + 1 + len(bw_map[nxt]) < best[1]:
                        tl = (sig, off, fw + (mv,), bw_map[nxt])
                        check_tile(tl)
                        best = (tl, len(tl[2]) + len(tl[3]))
                    if nxt not in fw_map and len(fw) + 1 < 6:
                        fw_map[nxt] = fw + (mv,)
                        q.append(nxt)
        assert best[0] is not None
        tile3_memo[key3] = best[0]
        return best[0]

    centered_cache = {}
    for seed_id_tile in (
        (
            (1, 0, 2, 4, 3, 5, 7, 6, 8, 10, 9, 11),
            6,
            (4, -7, 4, -9, 3, -6),
            (-5, 7, 6, 4, -1, -2),
        ),
        (
            (1, 0, 2, 4, 3, 5, 7, 6, 8, 10, 9, 11, 13, 12, 14),
            6,
            (4, -7, 4, -10, -12, -7, -9, 3, 2, -4, -6),
            (-7, -8, -9, -11, -6, -5, -6, -2),
        ),
    ):
        for eq in klein4_equivalents(seed_id_tile):
            ek = len(eq[0]) // 3
            eb = eq[1] // 3
            eu = tuple(UNITS.index(tuple(eq[0][3 * i + r] % 3 for r in range(3))) for i in range(ek))
            centered_cache[(ek, eb, eu)] = eq
    btab_cache = {}

    def build_centered_id_tile(k, b, u):
        ckey = (k, b, u)
        if ckey in centered_cache:
            return centered_cache[ckey]
        n, e = 3 * k, 3 * b
        if (n, e) not in btab_cache:
            idn = tuple(range(n))
            btab = {idn: ()}
            q = [idn]
            for depth in range(1, 5):
                nq = []
                for cur in q:
                    bw = btab[cur]
                    for pos in range(1, n - 2):
                        for sgn in (1, -1):
                            mv = sgn * pos
                            smv = ((e + pos - 1) % n + 1) * (-sgn)
                            prv = apply_circle_word(cur, (smv,))
                            if prv not in btab:
                                btab[prv] = (mv,) + bw
                                if depth < 4:
                                    nq.append(prv)
                q = nq
            btab_cache[(n, e)] = btab
        btab = btab_cache[(n, e)]
        sig = tuple(3 * i + UNITS[u[i]][r] for i in range(k) for r in range(3))
        start = tuple((sig[i] + e) % n for i in range(n))
        par = 0
        for ui in u:
            par ^= PAR6[ui]
        cap = 3 * b * (k - b) + par

        def lin_inv_e(cur):
            rel = [(cur[(e + j) % n] - e) % n for j in range(n)]
            return sum(1 for i in range(n) for j in range(i + 1, n) if rel[i] > rel[j])

        found = []
        vis_b = set()
        vis_f = set()

        def dfs_b(cur, rem, bm):
            if found:
                return
            if rem <= 4:
                if cur in btab and len(btab[cur]) <= rem:
                    found.append(bm + btab[cur])
                    return
                if rem == 0:
                    return
            if lin_inv_e(cur) > 3 * rem or (cur, rem) in vis_b:
                return
            vis_b.add((cur, rem))
            mvs = []
            for pos in range(1, n - 2):
                for sgn in (1, -1):
                    smv = ((e + pos - 1) % n + 1) * sgn
                    nxt = apply_circle_word(cur, (smv,))
                    li = lin_inv_e(nxt)
                    if li <= 3 * (rem - 1):
                        mvs.append((li, sgn * pos, nxt))
            mvs.sort()
            for _, mv, nxt in mvs:
                dfs_b(nxt, rem - 1, bm + (mv,))
                if found:
                    return

        def dfs_f(cur, df, fm):
            if found:
                return
            rem = cap - df
            if lin_inv_e(cur) <= 3 * rem and rem <= cap // 2 + 2:
                dfs_b(cur, rem, ())
                if found:
                    found[0] = (fm, found[0])
                    return
            if df >= cap // 2 + 2 or exact_circular_d2(cur) > 3 * rem or (cur, df) in vis_f:
                return
            vis_f.add((cur, df))
            mvs = []
            for pos in range(1, n - 2):
                for sgn in (1, -1):
                    mv = sgn * pos
                    nxt = apply_circle_word(cur, (mv,))
                    cd = exact_circular_d2(nxt)
                    if cd <= 3 * (rem - 1):
                        mvs.append((cd, lin_inv_e(nxt), mv, nxt))
            mvs.sort()
            for _, _, mv, nxt in mvs:
                dfs_f(nxt, df + 1, fm + (mv,))
                if found:
                    return

        dfs_f(start, 0, ())
        assert found, f"Failed centered id_{k}(b={b}, u={u})"
        fw, bw = found[0]
        tl = (sig, e, fw, bw)
        check_tile(tl)
        for eq in klein4_equivalents(tl):
            ek = len(eq[0]) // 3
            eb = eq[1] // 3
            eu = tuple(UNITS.index(tuple(eq[0][3 * i + r] % 3 for r in range(3))) for i in range(ek))
            if tuple(eq[0][3 * i] // 3 for i in range(ek)) == tuple(range(ek)):
                centered_cache[(ek, eb, eu)] = eq
        return tl

    block_memo = {}

    def get_block_tile(v, b, u):
        bkey = (v, b, u)
        if bkey in block_memo:
            if block_memo[bkey] is None:
                raise KeyError(bkey)
            return block_memo[bkey]
        k = len(v)
        if k == 1:
            if u == (0,) and b in (0, 1):
                res = ((0, 1, 2), 3 * b, (), ())
                block_memo[bkey] = res
                return res
            block_memo[bkey] = None
            raise KeyError(bkey)
        if k == 2:
            res = tile2_dict[(1 if v[0] == 1 else 0, b, u[0], u[1])]
            block_memo[bkey] = res
            return res
        if k == 3:
            res = get_tile3(v, b, u)
            block_memo[bkey] = res
            return res
        if k in (4, 5) and v == tuple(range(k)) and b in (k // 2, (k + 1) // 2):
            res = build_centered_id_tile(k, b, u)
            block_memo[bkey] = res
            return res
        best = lookup.get(bkey)
        if k == 8:
            block_memo[bkey] = best
            if best is None:
                raise KeyError(bkey)
            return best
        for j in range(2, k - 1):
            if all(x < j for x in v[:j]):
                vL = v[:j]
                vR = tuple(x - j for x in v[j:])
                for bL in range(max(0, b - (k - j)), min(j, b) + 1):
                    bR = b - bL
                    try:
                        cand = join_two(get_block_tile(vL, bL, u[:j]), get_block_tile(vR, bR, u[j:]))
                    except KeyError:
                        continue
                    if best is None or len(cand[2]) + len(cand[3]) < len(best[2]) + len(best[3]):
                        best = cand
        if k >= 4 and all(1 <= x < k - 1 for x in v[1:-1]):
            vc = 1 if v[0] == k - 1 else 0
            vin = tuple(x - 1 for x in v[1:-1])
            for bh in range(max(0, b - (k - 2)), min(2, b) + 1):
                th = cut2_dict.get((vc, bh, u[0], u[-1]))
                if th is None:
                    continue
                try:
                    tin = get_block_tile(vin, b - bh, u[1:-1])
                except KeyError:
                    continue
                cand = insert_many(th, [(3, tin)])
                if best is None or len(cand[2]) + len(cand[3]) < len(best[2]) + len(best[3]):
                    best = cand
        block_memo[bkey] = best
        if best is None:
            raise KeyError(bkey)
        return best

    def search_best_split_word(y, u, cap=75):
        best_w = None
        for p in range(3, 8):
            for s in range(10):
                vp = tuple((y[(s + i) % 10] - s - p) % 10 for i in range(10))
                # 2-block splits (including 2+8 SeedTiles and CutSp shrinking 7/8 -> 4..6)
                for kL in range(2, 9):
                    if not all(x < kL for x in vp[:kL]):
                        continue
                    kR = 10 - kL
                    vL, vR = vp[:kL], tuple(x - kL for x in vp[kL:])
                    uL = tuple(u[(s + i) % 10] for i in range(kL))
                    uR = tuple(u[(s + kL + i) % 10] for i in range(kR))
                    for bL in range(max(0, p - kR), min(kL, p) + 1):
                        bR = p - bL
                        rect = 3 * (bL * (kR - bR) + bR * (kL - bL))
                        if rect > 60:
                            continue
                        try:
                            tL = get_block_tile(vL, bL, uL)
                            tR = get_block_tile(vR, bR, uR)
                            joined = join_two(tL, tR)
                            cand = shifted_word(physical_word(joined), 3 * s, 30)
                            if len(cand) <= cap:
                                return cand
                        except KeyError:
                            pass
                    if kL in (2, 3, 7, 8):
                        kS = min(kL, kR)
                        kB = 10 - kS
                        if kL <= 3:
                            vS, vB, uS, uB = vL, vR, uL, uR
                        else:
                            vB, vS, uB, uS = vL, vR, uL, uR
                        subs3 = [[(a, 3)] for a in range(1, kB - 3) if vB[a:a + 3] == (a, a + 1, a + 2)]
                        subs2 = [a for a in range(1, kB - 2) if sorted(vB[a:a + 2]) == [a, a + 1]]
                        blk_opts = subs3 + [[(a, 2)] for a in subs2] + [
                            [(subs2[i], 2), (subs2[j], 2)]
                            for i in range(len(subs2))
                            for j in range(i + 1, len(subs2))
                            if subs2[j] >= subs2[i] + 2
                        ]
                        for blks in blk_opts:
                            rem_idx = {j for a, ln in blks for j in range(a, a + ln)}
                            keep = [j for j in range(kB) if j not in rem_idx]
                            if not (4 <= len(keep) <= 6):
                                continue
                            vals = [vB[j] for j in keep]
                            svals = sorted(vals)
                            vh = tuple(svals.index(x) for x in vals)
                            uh = tuple(uB[j] for j in keep)
                            req_cm = 0
                            rsf = 0
                            for a, ln in blks:
                                req_cm |= 1 << (a - rsf)
                                rsf += ln
                            for bS in range(max(0, p - kB), min(kS, p) + 1):
                                bB = p - bS
                                tS = get_block_tile(vS, bS, uS)
                                if len(blks) == 1:
                                    a0, ln0 = blks[0]
                                    for b0 in range(ln0 + 1):
                                        bh = bB - b0
                                        for cm, eq_h in cut_hosts.get((vh, bh, uh), ()):
                                            if (cm & req_cm) == req_cm:
                                                t0 = get_block_tile(tuple(x - a0 for x in vB[a0:a0 + ln0]), b0, uB[a0:a0 + ln0])
                                                tB = insert_many(eq_h, [(3 * a0, t0)])
                                                joined = join_two(tS, tB) if kL <= 3 else join_two(tB, tS)
                                                cand = shifted_word(physical_word(joined), 3 * s, 30)
                                                if len(cand) <= cap:
                                                    return cand
                                else:
                                    (a0, _), (a1, _) = blks
                                    for b0 in range(3):
                                        for b1 in range(3):
                                            bh = bB - b0 - b1
                                            for cm, eq_h in cut_hosts.get((vh, bh, uh), ()):
                                                if (cm & req_cm) == req_cm:
                                                    t0 = get_block_tile(tuple(x - a0 for x in vB[a0:a0 + 2]), b0, uB[a0:a0 + 2])
                                                    t1 = get_block_tile(tuple(x - a1 for x in vB[a1:a1 + 2]), b1, uB[a1:a1 + 2])
                                                    intervals = [(3 * a0, join_two(t0, t1))] if a1 == a0 + 2 else [(3 * a0, t0), (3 * (a1 - 2), t1)]
                                                    tB = insert_many(eq_h, intervals)
                                                    joined = join_two(tS, tB) if kL <= 3 else join_two(tB, tS)
                                                    cand = shifted_word(physical_word(joined), 3 * s, 30)
                                                    if len(cand) <= cap:
                                                        return cand
                # 3-block splits
                cuts = [0]
                mx = -1
                ok = True
                for i in range(10):
                    if vp[i] < cuts[-1]:
                        ok = False
                        break
                    mx = max(mx, vp[i])
                    if mx == i:
                        cuts.append(i + 1)
                if ok and len(cuts) >= 4:
                    for i1 in range(1, len(cuts) - 2):
                        for i2 in range(i1 + 1, len(cuts) - 1):
                            c1, c2 = cuts[i1], cuts[i2]
                            k0, k1, k2 = c1, c2 - c1, 10 - c2
                            if k0 > 6 or k1 > 6 or k2 > 6:
                                continue
                            v0 = vp[:c1]
                            v1 = tuple(x - c1 for x in vp[c1:c2])
                            v2 = tuple(x - c2 for x in vp[c2:])
                            u0 = tuple(u[(s + i) % 10] for i in range(k0))
                            u1 = tuple(u[(s + c1 + i) % 10] for i in range(k1))
                            u2 = tuple(u[(s + c2 + i) % 10] for i in range(k2))
                            for b0 in range(min(k0, p) + 1):
                                for b1 in range(max(0, p - b0 - k2), min(k1, p - b0) + 1):
                                    b2 = p - b0 - b1
                                    try:
                                        t0 = get_block_tile(v0, b0, u0)
                                        t1 = get_block_tile(v1, b1, u1)
                                        t2 = get_block_tile(v2, b2, u2)
                                        joined = join_two(join_two(t0, t1), t2)
                                        cand = shifted_word(physical_word(joined), 3 * s, 30)
                                        if len(cand) <= cap:
                                            return cand
                                    except KeyError:
                                        pass
        return best_w

    # (A) Replay all 100 odd (0,0,1,9) boards across all 5 t=24 residual classes!
    t24_words = 0
    max_t24 = 0
    for y in T24_CLASSES:
        for pos3 in range(10):
            for val3 in (3, 4):
                u = [5] * 10
                u[pos3] = val3
                u = tuple(u)
                best_w = search_best_split_word(y, u, 75)
                assert best_w is not None and len(best_w) <= 75, f"Missing <=75 word on {y} u={u}"
                board = tuple(3 * y[i] + UNITS[u[i]][r] for i in range(10) for r in range(3))
                assert apply_circle_word(board, best_w) == tuple(range(30))
                t24_words += 1
                max_t24 = max(max_t24, len(best_w))

    def search_contracted_or_unsplit_word(y, u, cap=75):
        # Replays unsplit or contracted fixed-run 6-site plans on y, u within cap turns
        for p in (5, 4, 6, 3, 7, 2, 8):
            origin = next((i for i in range(10) if (y[i] - p) % 10 != i), -1)
            if origin == -1:
                continue
            yr = [(y[(origin + i) % 10] - origin) % 10 for i in range(10)]
            vr = [(yr[i] - p) % 10 for i in range(10)]
            u_rot = [u[(origin + i) % 10] for i in range(10)]
            F = [i for i in range(10) if vr[i] == i]
            rp = sum(1 for i in range(10) if vr[i] != i and vr[i] > i)
            fn_req = p - rp
            if not (0 <= fn_req <= len(F)):
                continue
            runs = []
            for idx in F:
                if not runs or idx != runs[-1][-1] + 1:
                    runs.append([idx])
                else:
                    runs[-1].append(idx)

            def gen_r(run, pos=0):
                if pos == len(run):
                    return [(0, (), ())]
                out = []
                i0 = run[pos]
                for fn, wa, tls in gen_r(run, pos + 1):
                    out.append((fn, wa + ((i0, i0 + p),), tls))
                    out.append((fn + 1, wa + ((i0, i0 + p - 10),), tls))
                for L in range(2, min(4, len(run) - pos + 1)):
                    d = run[pos]
                    bs = [L // 2] + ([(L + 1) // 2] if L % 2 == 1 else [])
                    for b in bs:
                        ew_a = tuple(
                            [(d + r0, d + L - b + r0 + p - 10) for r0 in range(b)]
                            + [(d + b + r0, d + r0 + p) for r0 in range(L - b)]
                        )
                        for fn, wa, tls in gen_r(run, pos + L):
                            out.append((fn + b, wa + ew_a, tls + ((d, L, b),)))
                return out

            per_r = [gen_r(r) for r in runs]
            cands = []
            ws = [vr[i] + p - (10 if vr[i] > i else 0) if vr[i] != i else 0 for i in range(10)]

            def collect_plans(ri, fn, tls):
                if fn > fn_req:
                    return
                if ri == len(runs):
                    if fn == fn_req:
                        cands.append((ws[:], tls))
                    return
                for ofn, owa, otls in per_r[ri]:
                    for ii, vw in owa:
                        ws[ii] = vw
                    collect_plans(ri + 1, fn + ofn, tls + otls)

            collect_plans(0, 0, ())
            cands.sort(key=lambda item: -len(item[1]))
            for w_star, tls in cands:
                tile_objs = []
                tile_len = 0
                in_tile = set()
                for d, L, b in tls:
                    for r0 in range(L):
                        in_tile.add(d + r0)
                    tobj = get_block_tile(tuple(range(L)), b, tuple(u_rot[d:d + L]))
                    tile_objs.append((d, b, tobj))
                    tile_len += len(tobj[2]) + len(tobj[3])
                for wmode in (0, 1):
                    cw = w_star[:]
                    who = list(range(10))
                    steps = []
                    while cw != list(range(10)):
                        for k in range(10):
                            s = k if wmode == 0 else (9 - k)
                            t = (s + 1) % 10
                            inv_s = (cw[s] > cw[s + 1]) if s < 9 else (cw[9] > cw[0] + 10)
                            if inv_s:
                                steps.append((s, who[s], who[t]))
                                if s < 9:
                                    cw[s], cw[t] = cw[t], cw[s]
                                else:
                                    cw[9], cw[0] = cw[0] + 10, cw[9] - 10
                                who[s], who[t] = who[t], who[s]
                                break
                    mex = cap - 3 * len(steps) - tile_len
                    if mex < 0:
                        continue
                    last_st = [-1] * 10
                    for step_i, (_, pL, pR) in enumerate(steps):
                        last_st[pL] = step_i
                        last_st[pR] = step_i
                    act_bins = [i for i in range(10) if i not in in_tile]
                    if any(last_st[b] == -1 and u_rot[b] != 0 for b in act_bins):
                        continue
                    act_idx = {b: idx for idx, b in enumerate(act_bins)}
                    start_st = tuple(u_rot[b] for b in act_bins)
                    layers = [{start_st: (0, None, None)}]
                    for step_i, (_, pL, pR) in enumerate(steps):
                        cur = layers[-1]
                        nxt = {}
                        aL, aR = act_idx.get(pL, -1), act_idx.get(pR, -1)
                        lastL = step_i == last_st[pL]
                        lastR = step_i == last_st[pR]
                        for st, (cost, _, _) in cur.items():
                            gL = st[aL] if aL >= 0 else 0
                            gR = st[aR] if aR >= 0 else 0
                            a_opts = (0,) if aR < 0 else ((gR,) if lastR else range(6))
                            b_opts = (0,) if aL < 0 else ((gL,) if lastL else range(6))
                            for a in a_opts:
                                nR = comp[gR][inv6[a]]
                                for b in b_opts:
                                    nc = cost + H[a][b]
                                    if nc > mex:
                                        continue
                                    nL = comp[gL][inv6[b]]
                                    nst = list(st)
                                    if aL >= 0:
                                        nst[aL] = nL
                                    if aR >= 0:
                                        nst[aR] = nR
                                    nst = tuple(nst)
                                    if nst not in nxt or nc < nxt[nst][0]:
                                        nxt[nst] = (nc, st, (a, b))
                        layers.append(nxt)
                        if not nxt:
                            break
                    goal = (0,) * len(act_bins)
                    if len(layers) == len(steps) + 1 and goal in layers[-1]:
                        ab_seq = []
                        cur_st = goal
                        for si in range(len(steps), 0, -1):
                            _, prev_st, ab = layers[si][cur_st]
                            ab_seq.append(ab)
                            cur_st = prev_st
                        ab_seq.reverse()
                        w_rot = (
                            [mv for d, _, tobj in tile_objs for mv in shifted_word(tobj[2], 3 * d, 30)]
                            + [mv for (pos_s, _, _), (a, b) in zip(steps, ab_seq) for mv in shifted_word(H_words[a][b], 3 * pos_s, 30)]
                            + [mv for d, _, tobj in tile_objs for mv in shifted_word(tobj[3], 3 * ((d + p) % 10), 30)]
                        )
                        return shifted_word(w_rot, 3 * origin, 30)
        return None

    # (B) Replay all 20 odd (0,0,1,9) boards on hard t=22 Class 18 y = (0,6,5,8,9,2,1,7,3,4)
    c18_words = 0
    c18_split = 0
    c18_contr = 0
    y18 = HARD_T22_CLASS_18
    for pos3 in range(10):
        for val3 in (3, 4):
            u = [5] * 10
            u[pos3] = val3
            u = tuple(u)
            best_w = search_best_split_word(y18, u, 75)
            if best_w is not None:
                c18_split += 1
            else:
                best_w = search_contracted_or_unsplit_word(y18, u, 75)
                if best_w is not None:
                    c18_contr += 1
            assert best_w is not None and len(best_w) <= 75, f"Missing Class 18 word on u={u}"
            board = tuple(3 * y18[i] + UNITS[u[i]][r] for i in range(10) for r in range(3))
            assert apply_circle_word(board, best_w) == tuple(range(30))
            c18_words += 1
    assert c18_split > 0 and c18_contr > 0

    # (C) Replay a literal 30-site contracted fixed-run sorting word (ts.front + 6-site exchanges + ts.back)
    y_con = (0, 1, 7, 8, 9, 6, 5, 2, 3, 4)  # first Stage-2 orbit in ORBITS_758; fixed run at p=5!
    # At origin=0, p=5: v_5 = (5,6,2,3,4,1,0,7,8,9), fixed runs {2,3,4} (L=3, b=2) and {7,8,9} (L=3, b=1):
    u_con = (5, 3, 5, 2, 4, 1, 5, 5, 3, 2)
    t_run1 = get_tile3((0, 1, 2), 2, u_con[2:5])
    t_run2 = get_tile3((0, 1, 2), 1, u_con[7:10])
    # Construct w_star: non-fixed 0->0, 1->1, 5->6, 6->5; run1 {2,3,4} b=2 -> (-2,-1,7); run2 {7,8,9} b=1 -> (4,12,13)
    w_star = [0, 1, -2, -1, 7, 6, 5, 4, 12, 13]
    cw = w_star[:]
    who = list(range(10))
    steps = []
    while cw != list(range(10)):
        for s in range(10):
            t = (s + 1) % 10
            inv_step = (cw[s] > cw[s + 1]) if s < 9 else (cw[9] > cw[0] + 10)
            if inv_step:
                steps.append((s, who[s], who[t]))
                if s < 9:
                    cw[s], cw[t] = cw[t], cw[s]
                else:
                    cw[9], cw[0] = cw[0] + 10, cw[9] - 10
                who[s], who[t] = who[t], who[s]
                break
    act_bins = [0, 1, 5, 6]
    act_idx = {b: idx for idx, b in enumerate(act_bins)}
    start_st = tuple(u_con[b] for b in act_bins)
    layers = [{start_st: (0, None, None)}]
    for pos_s, pL, pR in steps:
        cur = layers[-1]
        nxt = {}
        aL, aR = act_idx.get(pL, -1), act_idx.get(pR, -1)
        for st, (cost, _, _) in cur.items():
            gL = st[aL] if aL >= 0 else 0
            gR = st[aR] if aR >= 0 else 0
            for a in ([0] if aR < 0 else range(6)):
                nR = comp[gR][inv6[a]]
                for b in ([0] if aL < 0 else range(6)):
                    nL = comp[gL][inv6[b]]
                    nst = list(st)
                    if aL >= 0:
                        nst[aL] = nL
                    if aR >= 0:
                        nst[aR] = nR
                    nst = tuple(nst)
                    nc = cost + H[a][b]
                    if nst not in nxt or nc < nxt[nst][0]:
                        nxt[nst] = (nc, st, (a, b))
        layers.append(nxt)
    goal = (0, 0, 0, 0)
    assert goal in layers[-1]
    ab_seq = []
    cur_st = goal
    for step_i in range(len(steps), 0, -1):
        _, prev_st, ab = layers[step_i][cur_st]
        ab_seq.append(ab)
        cur_st = prev_st
    ab_seq.reverse()
    w_con = (
        list(shifted_word(t_run1[2], 3 * 2, 30))
        + list(shifted_word(t_run2[2], 3 * 7, 30))
        + [mv for (pos_s, _, _), (a, b) in zip(steps, ab_seq) for mv in shifted_word(H_words[a][b], 3 * pos_s, 30)]
        + list(shifted_word(t_run1[3], 3 * ((2 + 5) % 10), 30))
        + list(shifted_word(t_run2[3], 3 * ((7 + 5) % 10), 30))
    )
    assert len(w_con) <= 76
    board_con = tuple(3 * y_con[i] + UNITS[u_con[i]][r] for i in range(10) for r in range(3))
    assert apply_circle_word(board_con, w_con) == tuple(range(30))

    print(f"[4/5] Physically assembled & replayed {t24_words} t=24 words (max {max_t24} <= 75), {c18_words} Class-18 words (<= 75),")
    print(f"      and literal 30-site contracted fixed-run word ({len(w_con)} <= 76 turns).")


def exact_circular_d2(perm):
    n = len(perm)
    d = [(perm[i] - i) % n for i in range(n)]
    q = sum(d) // n
    order = sorted(range(n), key=lambda i: d[i], reverse=True)
    w = [i + d[i] for i in range(n)]
    for idx in order[:q]:
        w[idx] -= n
    inv = 0
    for i in range(n):
        for j in range(i + 1, n):
            if w[i] > w[j]:
                inv += (w[i] - w[j] + n - 1) // n
            elif w[j] > w[i] + n:
                inv += (w[j] - w[i] - 1) // n
    return inv


def perm_parity(perm):
    n = len(perm)
    vis = [False] * n
    cyc = 0
    for i in range(n):
        if not vis[i]:
            cyc += 1
            cur = i
            while not vis[cur]:
                vis[cur] = True
                cur = perm[cur]
    return (n - cyc) & 1


def verify_step5_sharp_76_witness(tile2_dict):
    x_star = [(i + 15) % 30 for i in range(30)]
    x_star[0], x_star[1] = x_star[1], x_star[0]
    x_star = tuple(x_star)
    d2 = exact_circular_d2(x_star)
    par = perm_parity(x_star)
    assert d2 == 224 and par == 0
    lb = (d2 + 2) // 3
    if (lb & 1) != par:
        lb += 1
    assert lb == 76

    tL = tile2_dict[(0, 1, 2, 0)]
    assert len(tL[2]) + len(tL[3]) == 4
    tR = (tuple(range(24)), 12, exchange_word(0, 12, 12, 24), ())
    check_tile(tR)
    joined = join_two(tL, tR)
    w76 = physical_word(joined)
    assert len(w76) == 76 and apply_circle_word(x_star, w76) == tuple(range(30))
    print("[5/5] Verified sharp 76-turn witness x_* = R_15 o (0 1) in S_3 \\wr S_10: d_2(x_*) = 224 (even),")
    print("      d_4(x_*) = 76 = B_30, establishing max_{x in S_3 \\wr S_10} d_4(x) = 76 = B_30.")


def main():
    parser = argparse.ArgumentParser(description="Standalone verifier for Task AGY-8")
    parser.add_argument(
        "--cert-file",
        type=Path,
        default=Path(__file__).resolve().parent / "ten_bin_restored_certificates.txt",
    )
    args = parser.parse_args()
    comp, inv6, H, H_words, tile2_dict, cut2_dict = verify_step1_algebra_and_burnside()
    _, lookup, cut_hosts = load_and_verify_certificates(args.cert_file)
    verify_step3_stage4_and_symmetry_transfer()
    verify_step4_physical_30site_replays(comp, inv6, H, H_words, tile2_dict, cut2_dict, lookup, cut_hosts)
    verify_step5_sharp_76_witness(tile2_dict)
    print("ALL TASK AGY-8 PYTHON CHECKS PASSED.")


if __name__ == "__main__":
    main()
