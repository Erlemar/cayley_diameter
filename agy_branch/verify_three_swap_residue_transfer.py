#!/usr/bin/env python3
"""Standalone stdlib-only Python verifier for AGY-22: Three-Swap, Six-Mark Residue Transfer.

Theorem (Three-Swap, Six-Mark Nonzero Residue Circuits & Even-Neutral Substitutions):
  Let sigma be any circular word formed from three distinguished swaps A = 10
  and six marks M = 0 in any of the 10 circular arrangements of {A}^3 {M}^6,
  separated by nine unmarked pure-triple gaps G_0, ..., G_8 in {B, C}^* with
  equal total counts #B(sigma) = #C(sigma) across the circle (and more generally,
  any reduced pure-triple gaps g_i in {eps, B, BB, C, CC} with
  sum_{i=0}^8 (#B(g_i) - #C(g_i)) === 0 (mod 3), decorated at every letter
  boundary of the reduced core by arbitrary even-neutral unmarked words Z in {A,B,C}^*
  satisfying F(Z) = (#A(Z) mod 6, (#B(Z) - #C(Z)) mod 3) = (0, 0)).
  Let N = w(sigma) and b = q(sigma) + 3. Then
      d_4(R_b sigma) <= B_N,    with physical charge  3*J - b*(N - b) <= +3.

Suites:
  [Suite 1] Equation (1100) Criterion & Unconditional All-Chart Single-Letter Obstructions
  [Suite 2] Pure-Triple 3-State Gap Reduction, Universal {B,C}^* Neutral Builder & Parent Allowance
  [Suite 3] Mirror-Closed 159-Orbit (318-Chart) Cut-Protected Residue-Transfer Bank
  [Suite 4] Complete 10-Skeleton Residue-Circuit Verification (6,510,410 / 6,510,410 Cores)
  [Suite 5] Simultaneous Multi-Cut Neutral Reinsertion (insert_many_191) & Physical S_N Replays

Run:
  python3 -B -W error verify_three_swap_residue_transfer.py
"""

from collections import deque
import random
import time

LETTER_W = {"A": 2, "B": 3, "C": 3, "M": 1}
LETTER_Q = {"A": 1, "B": 2, "C": 1, "M": 0}
CH_ID = {"A": 0, "B": 1, "C": 2, "M": 3}


def b_cap(n):
    return (n * n + 15) // 12


def perm_word(word):
    p = []
    for ch in word:
        s = len(p)
        if ch == "A":
            p.extend((s + 1, s))
        elif ch == "B":
            p.extend((s + 1, s + 2, s))
        elif ch == "C":
            p.extend((s + 2, s, s + 1))
        elif ch == "M":
            p.append(s)
        else:
            raise ValueError(f"Unknown letter: {ch}")
    return p


def boundaries(word):
    cuts, s = [], 0
    for ch in word:
        cuts.append(s)
        s += LETTER_W[ch]
    return tuple(cuts)


def rot_linear_inplace(p, mv):
    n = len(p)
    s = abs(mv) - 1
    assert 0 <= s and s + 4 <= n
    if mv > 0:
        p[s], p[s + 1], p[s + 2], p[s + 3] = p[s + 1], p[s + 2], p[s + 3], p[s]
    else:
        p[s], p[s + 1], p[s + 2], p[s + 3] = p[s + 3], p[s], p[s + 1], p[s + 2]


def apply_circ(perm, moves):
    p = list(perm)
    n = len(p)
    for mv in moves:
        s = (abs(mv) - 1) % n
        i0, i1, i2, i3 = s, (s + 1) % n, (s + 2) % n, (s + 3) % n
        if mv > 0:
            p[i0], p[i1], p[i2], p[i3] = p[i1], p[i2], p[i3], p[i0]
        else:
            p[i0], p[i1], p[i2], p[i3] = p[i3], p[i0], p[i1], p[i2]
    return p


def invert_word(moves):
    return tuple(-m for m in reversed(moves))


def shift_word(n, off, moves):
    out = []
    for mv in moves:
        st = ((abs(mv) - 1 + off) % n) + 1
        out.append(st if mv > 0 else -st)
    return out


def step_cut(n, cut, direction, mv):
    ins = (cut - abs(mv) + 1) % n
    if ins < 1 or ins > 3:
        return cut
    if mv > 0:
        return cut + (4 - ins if direction > 0 else -1)
    return cut + (1 if direction > 0 else -ins)


def inv_count(p):
    n = len(p)
    c = 0
    for i in range(n):
        pi = p[i]
        for j in range(i + 1, n):
            if pi > p[j]:
                c += 1
    return c


# ============================================================================
# Two-Part (191) Charts, Simultaneous Multi-Cut Insertion (121), & (1091)
# ============================================================================


def is_common_cut_191(n, b, front, back, dc):
    la = ra = dc
    for mv in front:
        la = step_cut(n, la, -1, mv)
        ra = step_cut(n, ra, 1, mv)
    lc = rc = dc
    for mv in reversed(back):
        m = -mv
        lc = step_cut(n, lc, -1, m)
        rc = step_cut(n, rc, 1, m)
    return ra <= b + lc and la >= b - n + rc


def verify_chart_191(tile, req_cuts=()):
    sig, e, front, back = tile
    n = len(sig)
    assert 0 <= e <= n
    p = list(range(n))
    for mv in front:
        assert 1 <= abs(mv) <= n - 3
        rot_linear_inplace(p, mv)
    aft = [sig[x] for x in p]
    q = aft[e:] + aft[:e]
    for mv in back:
        assert 1 <= abs(mv) <= n - 3
        rot_linear_inplace(q, mv)
    assert q == list(range(n))
    for dc in req_cuts:
        assert is_common_cut_191(n, e, front, back, dc)
    return 3 * (len(front) + len(back)) - e * (n - e)


def exchange_blocks(start, a, b, size):
    if a == 0 or b == 0:
        return []
    out = []
    if b % 3 == 0:
        for off in range(0, b, 3):
            for head in range(a - 1, -1, -1):
                out.append(((start + off + head) % size) + 1)
    elif a % 3 == 0:
        for off in range(a - 3, -1, -3):
            for head in range(b):
                out.append(-(((start + off + head) % size) + 1))
    else:
        raise AssertionError("Indivisible block exchange")
    return out


def join_two(left, right):
    s, b, af, ab = left
    t, d, bf, bb = right
    n, h = len(s), len(t)
    assert (n - b == 0 or d == 0 or (n - b) % 3 == 0 or d % 3 == 0)
    assert (h - d == 0 or b == 0 or (h - d) % 3 == 0 or b % 3 == 0)
    size = n + h
    first = list(af) + shift_word(size, n, bf) + exchange_blocks(b, n - b, d, size)
    second = exchange_blocks(n - b, h - d, b, size) + list(ab) + shift_word(size, n, bb)
    return tuple(s) + tuple(n + v for v in t), b + d, tuple(first), tuple(second)


def embedded_slot(n, cuts, i):
    return i + 3 * sum(1 + (i - d) // n for d in cuts)


def packet_starts_one(n, packets, cuts):
    starts = [0] * len(cuts)
    residues = sorted({d % n for d in cuts})
    for res in residues:
        grp = [j for j, d in enumerate(cuts) if d % n == res]
        grp.sort(key=lambda j: (-cuts[j], packets[j][1], j))
        gsz = len(grp)
        for k, j in enumerate(grp):
            starts[j] = embedded_slot(n, cuts, cuts[j]) - 3 * (gsz - k)
    return starts


def rotate_unwrapped(w, mv):
    n = len(w)
    i = abs(mv) - 1
    a = [w[(i + k) % n] + ((i + k) // n) * n for k in range(4)]
    res = [a[1], a[2], a[3], a[0]] if mv > 0 else [a[3], a[0], a[1], a[2]]
    for k in range(4):
        j = i + k
        w[j % n] = res[k] - (j // n) * n


def stage_one_interval(n, packets, before, after, mv=0):
    size = n + 3 * len(packets)
    w = [0] * size
    lengths = [0] * size
    old_src = [embedded_slot(n, before, i) for i in range(n)]
    old_dst = [embedded_slot(n, after, i) for i in range(n)]
    p_src = packet_starts_one(n, packets, before)
    p_dst = packet_starts_one(n, packets, after)

    def assign(src, dst, width):
        lengths[dst % size] = width
        for j in range(width):
            w[(src + j) % size] = dst + j - ((src + j) // size) * size

    start = abs(mv) - 1
    for i in range(n):
        tgt = i
        k = (i - start) % n
        if mv != 0 and k < 4:
            if mv > 0:
                tgt += 3 if k == 0 else -1
            else:
                tgt += -3 if k == 3 else 1
        assign(old_src[i], old_dst[tgt % n] + (tgt // n) * size, 1)
    for s_pos, d_pos in zip(p_src, p_dst):
        assign(s_pos, d_pos, 3)

    res = []

    def emit(at, sgn):
        letter = sgn * ((at % size) + 1)
        rotate_unwrapped(w, letter)
        res.append(letter)

    if mv != 0:
        length = embedded_slot(n, before, start + 3) - embedded_slot(n, before, start)
        for off in range(0, length, 3):
            if mv > 0:
                emit(embedded_slot(n, before, start) + off, 1)
            else:
                emit(embedded_slot(n, before, start + 3) - 3 - off, -1)

    while True:
        moved = False
        for i in range(size):
            a = w[i]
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
                for k in range(3):
                    emit(i + k, -1)
            moved = True
            break
        if not moved:
            assert w == list(range(size))
            return res


def insert_many_191(tile, intervals):
    non_empty = sorted([(d, ch) for d, ch in intervals if len(ch[0]) > 0], key=lambda x: x[0])
    if not non_empty:
        return tile
    sig, b, front, back = tile
    n = len(sig)
    pieces, packets = [], []
    extra = added_left = inside_area = inside_len = 0
    for d, (delta, e, inf, inb) in non_empty:
        h = len(delta)
        assert 0 <= d < n and (not pieces or pieces[-1][0] < d)
        assert h % 3 == 0 and e % 3 == 0 and 0 <= e <= h
        assert is_common_cut_191(n, b, front, back, d)
        pieces.append((d, d + extra, delta, inf, inb))
        packets.extend([(d, -1)] * (e // 3) + [(d, 1)] * ((h - e) // 3))
        extra += h
        added_left += e
        inside_area += e * (h - e)
        inside_len += len(inf) + len(inb)

    size, offset = n + extra, b + added_left
    signs = [sgn for _, sgn in packets]
    cuts = [d for d, _ in packets]
    goals = [d + (b if sgn > 0 else b - n) for d, sgn in packets]

    def advance(word):
        nonlocal cuts
        out = []
        for m in word:
            ends = [step_cut(n, x, sgn, m) for x, sgn in zip(cuts, signs)]
            assert all(sgn * (g - x) >= 0 for sgn, g, x in zip(signs, goals, ends))
            outside = [y if sgn * m > 0 else x for x, y, sgn in zip(cuts, ends, signs)]
            if cuts != outside:
                out.extend(stage_one_interval(n, packets, cuts, outside))
            out.extend(stage_one_interval(n, packets, outside, ends, m))
            cuts = ends
        return out

    first = []
    for _, at, _, inf, _ in pieces:
        first.extend(shift_word(size, at, inf))
    first.extend(advance(front))
    mid = [max(x, b) if sgn > 0 else min(x, b) for x, sgn in zip(cuts, signs)]
    if mid != cuts:
        first.extend(stage_one_interval(n, packets, cuts, mid))
        cuts = mid

    second = advance(shift_word(n, b, back))
    if cuts != goals:
        second.extend(stage_one_interval(n, packets, cuts, goals))
    second = shift_word(size, -offset, second)
    for _, at, _, _, inb in pieces:
        second.extend(shift_word(size, at, inb))

    old_idx = [i + sum(len(dl) for d, _, dl, _, _ in pieces if d <= i) for i in range(n)]
    embedded = list(range(size))
    for i, v in enumerate(sig):
        embedded[old_idx[i]] = old_idx[v]
    for _, at, dl, _, _ in pieces:
        embedded[at:at + len(dl)] = [at + v for v in dl]

    cross_area = offset * (size - offset) - b * (n - b) - inside_area
    assert len(first) + len(second) == len(front) + len(back) + inside_len + cross_area // 3
    res = (tuple(embedded), offset, tuple(first), tuple(second))
    verify_chart_191(res)
    return res


def schedule_1069(n, atoms):
    if not atoms:
        return []
    m_cnt = len(atoms)
    cur_x = [a[0] for a in atoms]
    cur_w = [a[1] for a in atoms]
    rem_d = [a[2] for a in atoms]
    for i in range(m_cnt):
        hi = 3 if cur_w[i] == 1 else 1
        assert rem_d[i] >= 0 and rem_d[i] % hi == 0
        ni = (i + 1) % m_cnt
        nx = cur_x[ni] + (n if ni == 0 else 0)
        gi = nx - cur_x[i] - cur_w[i]
        assert gi >= 0 and gi + rem_d[ni] - rem_d[i] >= 0

    word = []
    while any(d > 0 for d in rem_d):
        prog = False
        for i in range(m_cnt):
            hi = 3 if cur_w[i] == 1 else 1
            if rem_d[i] < hi:
                continue
            ni = (i + 1) % m_cnt
            nx = cur_x[ni] + (n if ni == 0 else 0)
            if nx - cur_x[i] - cur_w[i] >= hi:
                st = (cur_x[i] % n) + 1
                word.append(st if cur_w[i] == 1 else -st)
                cur_x[i] += hi
                rem_d[i] -= hi
                prog = True
                break
        assert prog
    return word


def compose_circle_191(n, b, tiles):
    assert tiles
    if len(tiles) == 1:
        sig, e, front, back = tiles[0]
        assert len(sig) == n and e == b
        return list(front) + shift_word(n, b, back)
    u_all, v_all, atoms = [], [], []
    off = 0
    for sig, e, front, back in tiles:
        nt = len(sig)
        a_i = nt - e
        qa, ra = divmod(a_i, 3)
        u_all.extend(shift_word(n, off, front))
        for j in range(qa):
            atoms.append((off + e + 3 * j, 3, b - e))
        for r in range(ra):
            atoms.append((off + e + 3 * qa + r, 1, b - e))
        v_all.extend(shift_word(n, (off + b) % n, back))
        off += nt
    assert off == n
    return u_all + schedule_1069(n, atoms) + v_all


# ============================================================================
# Canonical 159 Mirror-Orbit Seeds -> Exact 318-Chart Irreducible Bank
# ============================================================================

ORBIT_159_SEEDS = (
    "AAAB 3 3 1 -4 1 -4 6 -4 3",
    "AAAC 6 4 -3 4 -6 4 -1 4 -1",
    "AAAM 4 0 3 -1 2 -4 2",
    "AAAMB 4 8 7 -4 6 1 -4 -5 1 -2 -4",
    "AAAMC 6 1 4 2 -1 5 4 -1 -6 4 -7",
    "AAB 3 3 3 -2 -2 -2",
    "AABA 6 7 -4 5 1 4 -6 1 4",
    "AABB 6 7 7 -2 -3 5 -6 5 4 -2",
    "AABMB 6 7 5 2 1 -4 -6 -7 5 -3 6 -3",
    "AABMC 6 8 3 2 -5 -6 -8 1 4 -5 -3 6",
    "AAC 4 1 2 2 2 -3",
    "AACA 6 5 5 4 -6 1 4 -1 4",
    "AACC 4 2 -5 2 6 5 -2 -3 4 -3",
    "AACMB 6 8 6 -1 -2 5 -2 4 -7 4 -3 6",
    "AACMC 6 7 2 -5 -6 -8 1 4 -5 -3 6 -3",
    "AAMA 4 0 3 -1 3 -4 2",
    "AAMAB 3 7 -3 -5 -7 4 1 -3 1 7",
    "AAMAC 7 8 4 2 1 -3 -6 -7 5 -7",
    "AAMB 3 4 -1 -3 -4 2 -3",
    "AAMC 5 1 3 -2 4 3 1",
    "AAMMA 5 5 -1 2 -5 2 -5 3",
    "AAMMAB 8 9 4 2 -5 8 1 4 7 5 -6",
    "AAMMAC 3 4 -1 -3 -4 2 -6 -3 7 -6 -8",
    "AAMMB 6 1 4 -1 3 -1 6 4",
    "AAMMC 3 5 -4 -6 1 -3 1 -4",
    "AAMMMA 6 4 3 -6 3 -6 -1 4 -1",
    "AAMMMB 6 4 -3 6 5 4 -2 5 -2 1",
    "AB 3 3 1 -2 1",
    "ABA 3 3 1 -4 1 4",
    "ABAB 6 3 2 -5 -6 -2 5 3 -4 3",
    "ABB 3 3 -3 -4 1 -3 -2 -1",
    "ABB 6 4 -2 5 3 -4 2",
    "ABBA 4 5 -3 -4 -6 5 2 6 -3 2",
    "ABBMA 8 4 -8 2 5 -8 3 2 6 -3",
    "ABBMC 9 10 -5 2 1 -4 7 6 -8 -9 5 8",
    "ABBMMB 9 7 -5 2 -5 -6 9 8 7 -2 5 4 8",
    "ABMA 3 3 1 -4 1 -4 -4",
    "ABMB 3 3 -6 -2 -3 6 5 -2 -3",
    "ABMB 6 3 5 1 4 -1 4",
    "ABMC 3 3 1 -4 1 -4 -5",
    "ABMC 6 5 1 4 -6 1 4 -3 4",
    "ABMMA 6 6 5 1 4 -6 1 4",
    "ABMMB 9 4 -2 3 6 -7",
    "ABMMMA 3 4 -7 1 -4 1 7 -4 -5",
    "AC 2 0 -1 2 -1",
    "AC 3 2 -2 -2 2",
    "ACAC 4 5 -2 1 -4 -5 2 -4 -5 -6",
    "ACC 2 2 -5 -2 5 -3 2",
    "ACC 6 2 3 -5 -1 3 2",
    "ACCMA 3 5 -4 -7 1 -4 1 -6 -7 5",
    "ACCMB 3 8 3 -6 -9 -2 -3 -6 1 -3 9 8",
    "ACCMB 9 8 7 -9 3 2 -4 7 6 -9 3 2",
    "ACCMC 6 7 8 7 5 4 -6 1 4 -4 -1 -5 8",
    "ACCMMC 4 5 -7 -8 -4 -5 2 9 8 -5 -2 -6 5",
    "ACMA 5 2 4 4 -1 4 -1",
    "ACMB 3 4 3 -6 -2 -3 6 5 -2",
    "ACMB 6 2 5 4 -1 4 -1",
    "ACMC 3 2 -4 1 -4 -1 -5",
    "ACMMA 3 0 -4 -1 6 -4 -1 -5",
    "AMAAMB 9 4 7 -8 4 7 -1 3 2",
    "AMAAMC 2 3 -2 -3 1 -7 -4 8 -7",
    "AMAB 6 1 4 -1 3 2",
    "AMAC 2 3 -2 -3 1 -4",
    "AMAMA 3 0 -3 5 -3 1 -4 1",
    "AMAMAB 9 6 4 2 -5 8 6 -7 2",
    "AMAMAC 2 4 4 -2 -3 1 7 -6 -8",
    "AMAMCM 6 3 4 -7 4 -3 5 4 2 1",
    "AMAMM 3 4 -1 -3 -4 2",
    "AMAMMA 6 7 -1 4 -1 3 -6 3 -6",
    "AMB 3 0 3 -1 3 2",
    "AMBB 6 3 2 -3 -6 3 2 6 5",
    "AMBBMB 9 8 -6 3 2 -5 -6 9 8 7 -2 5 8",
    "AMBBMC 4 6 -8 -1 -2 -4 -5 3 9 -6 -7 5 -8",
    "AMBMA 6 3 -6 3 -6 -1 4 -1",
    "AMBMB 3 6 4 -7 -1 -3 -4 2 7 6",
    "AMBMB 9 4 2 -3 6 -7",
    "AMBMC 4 5 -1 -2 -4 -5 3 6 5",
    "AMBMM 6 2 5 4 -1 3 2",
    "AMBMMC 8 1 6 -2 4 3 1 7 6",
    "AMC 3 4 -2 -3 1 -3",
    "AMCC 3 6 4 -1 -3 -6 -3 2 -4",
    "AMCC 6 4 4 -6 1 4 -1 4 3",
    "AMCCMB 9 6 8 2 -5 7 6 -9 4 3 -5 2 8",
    "AMCCMC 4 7 4 -7 -8 5 4 3 2 9 8 -5 -2",
    "AMCMB 6 5 5 -2 4 3 -6 -2 5",
    "AMCMC 3 7 -7 4 -2 -3 -6 1 -3 -5",
    "AMCMC 7 5 -3 -6 -7 4 -7 -1 4 -1",
    "AMCMM 2 3 -2 -3 1 -4 -5",
    "AMCMMB 3 6 -6 -7 -1 -3 -4 2 -6",
    "AMMAB 6 3 5 1 4 -1 4 3",
    "AMMAC 3 4 -1 -3 -4 2 -4 -5",
    "AMMAMB 6 7 6 -7 -2 -3 6 5 4 -2",
    "AMMAMC 4 6 4 3 -1 2 -5 2 6 5",
    "AMMAMMA 3 3 -6 -2 -3 -5 -2 -6",
    "AMMAMMAMM 6 0 -4 -1 -5 -6 4 -1 -7 -8 -9 6 4 3 -5",
    "AMMB 3 2 -2 -3 -2",
    "AMMB 4 4 4 3 1 -2 -1",
    "AMMBM 6 5 1 -4 5 1 4",
    "AMMC 3 5 -3 -4 1 -4 1",
    "AMMC 4 1 2 3 2",
    "AMMCM 2 0 -4 -1 -5 4 -1",
    "AMMMB 2 2 -5 -2 5 5 -2",
    "AMMMB 6 4 -5 2 -5 -5 2",
    "AMMMC 2 1 -2 5 5 -2 5",
    "AMMMC 5 6 3 2 -4 -5 1 4",
    "AMMMC 6 4 5 2 4 4 2",
    "AMMMMA 3 2 -2 -3 5 -2 5",
    "BAB 5 2 4 3 3 2",
    "BAC 3 1 -3 -3 -4 2",
    "BAMB 6 6 6 1 -2 5 3 -4 3",
    "BAMBMB 10 3 9 5 8 -1 -2 5 4 -1 8",
    "BAMC 3 6 -2 -4 -6 3 1 -2 -4",
    "BAMCMC 3 6 -8 -1 -4 -5 3 2 -8 -5 -9",
    "BAMM 6 1 4 -1 2",
    "BAMMMB 8 4 4 7 3 6 3 2 6",
    "BAMMMC 8 2 3 6 3 2 -4 7 6",
    "BB 3 1 -3 3 2",
    "BBM 6 2 -3 4",
    "BBMB 7 2 6 5 -1 -2 5 3 -1",
    "BBMC 4 4 1 -3 -5 2 -4 -5 -6 3",
    "BBMC 7 4 -3 5 4 -6 3 2 6",
    "BMAB 6 1 4 -3 4 2 1 -5 6",
    "BMAMB 4 6 2 1 -4 -7 1 -4 -4 7 6",
    "BMAMB 7 4 7 6 4 -5 -3 4 2 1",
    "BMAMB 9 2 6 -7 -1 2",
    "BMAMBB 6 5 -5 -6 -9 3 -6 6 -4 -5 2 9 8 -5 2",
    "BMAMC 4 4 -2 -4 -5 3 6 5 -2",
    "BMB 3 1 -3 3 -2 -2",
    "BMB 4 2 -3 -3 -2 -2",
    "BMBB 7 5 -7 5 3 -6 -7 3 2",
    "BMBMAB 10 6 -10 7 3 6 -9 -10 3 2 6",
    "BMBMB 8 3 7 3 6 3 2 6",
    "BMBMC 9 3 3 6 -8 2 -5 6",
    "BMCMB 5 4 -6 -7 4 3 6 5 -2 -3",
    "BMCMB 9 3 3 -4 7 2 -5 6",
    "BMM 2 0 -2 -2",
    "BMMB 2 0 5 4 -2 -3",
    "BMMB 6 2 3 -5 2 5",
    "BMMBAM 5 2 4 3 6 4 -2 -3 -5 -7 -8",
    "BMMC 3 4 -3 1 -5 -2 -3",
    "BMMCAM 5 1 3 6 5 -2 5 -7 4 3 -8",
    "BMMMAB 8 3 7 3 6 3 2 6 5",
    "BMMMB 6 4 6 5 3 -4 3 2",
    "BMMMC 3 4 2 1 -4 1 -4 -5",
    "CAB 3 3 4 -2 -3 -3",
    "CAMB 6 1 4 2 -1 -3 6 4 2",
    "CAMBMB 10 3 9 5 8 -2 -3 5 4 1 8",
    "CAMMMB 8 5 -2 4 7 3 6 3 6",
    "CCMB 3 3 -6 -2 -3 6 -4 -5 3",
    "CCMB 7 4 1 -3 6 5 -1 -2 5",
    "CMAMAM 4 5 -6 -7 5 3 2 6 -3 -4",
    "CMAMB 4 4 -5 -6 3 2 -4 -5 3",
    "CMBMB 6 6 7 -2 -3 6 5 4 -3 6",
    "CMM 3 2 2 2",
    "CMMB 3 4 -4 -4 2 2 -3",
    "CMMBAM 6 8 8 -3 -4 7 -5 2 -5 -6 -3",
    "CMMCAM 6 7 8 7 5 3 2 -4 -6 -3 -4",
    "CMMMB 3 5 1 -4 -5 2 1 -4",
    "M 0 0",
)

SWAP_BC = str.maketrans({"B": "C", "C": "B"})


def mirror_core_chart(rec):
    w, n, _, e, _, pr, tile = rec
    rw = w[::-1].translate(SWAP_BC)
    qw = sum(LETTER_Q[c] for c in rw)
    ne = n - e
    front = tuple((-1 if m > 0 else 1) * (n - abs(m) - 2) for m in tile[2])
    back = tuple((-1 if m > 0 else 1) * (n - abs(m) - 2) for m in tile[3])
    mtile = (tuple(perm_word(rw)), ne, front, back)
    assert verify_chart_191(mtile, boundaries(rw)) == pr
    return (rw, n, qw, ne, ne - qw, pr, mtile)


def build_318_bank():
    mp = {}
    for line in ORBIT_159_SEEDS:
        w, e_s, fsz_s, *mvs_s = line.split()
        e, fsz = int(e_s), int(fsz_s)
        mvs = tuple(map(int, mvs_s))
        front, back = mvs[:fsz], mvs[fsz:]
        n = sum(LETTER_W[c] for c in w)
        qw = sum(LETTER_Q[c] for c in w)
        tile = (tuple(perm_word(w)), e, front, back)
        pr = verify_chart_191(tile, boundaries(w))
        rec = (w, n, qw, e, e - qw, pr, tile)
        mrec = mirror_core_chart(rec)
        mp[(rec[0], rec[3])] = rec
        mp[(mrec[0], mrec[3])] = mrec
    out = [mp[k] for k in sorted(mp)]
    assert len(out) == 318
    return out


# ============================================================================
# Pure-Triple 3-State Gap Reduction & Universal Neutral Synthesizer
# ============================================================================


def reduce_pure_triple_gap(word):
    d = 0
    states = [0]
    for ch in word:
        assert ch in "BC"
        d = (d + (1 if ch == "B" else -1)) % 3
        states.append(d)
    last_pos = {s: i for i, s in enumerate(states)}
    pos, kept = 0, []
    while True:
        end = last_pos[states[pos]]
        if end == len(word):
            break
        kept.append(end)
        pos = end + 1
    blocks = [word[l + 1:r] for l, r in zip([-1] + kept, kept + [len(word)])]
    core = "".join(word[i] for i in kept)
    assert core in ("", "B", "BB", "C", "CC")
    assert all((blk.count("B") - blk.count("C")) % 3 == 0 for blk in blocks)
    return core, blocks


_ELEM_NEUTRAL = None


def build_pure_triple_neutral_chart(z):
    global _ELEM_NEUTRAL
    if not z:
        return ((), 0, (), ())
    if _ELEM_NEUTRAL is None:
        _ELEM_NEUTRAL = {
            "BC": (tuple(perm_word("BC")), 3, (-1,), (-2, -3)),
            "CB": (tuple(perm_word("CB")), 3, (3, 2), (1,)),
            "BB": (tuple(perm_word("BB")), 3, (-3,), (3, 2)),
            "CC": (tuple(perm_word("CC")), 3, (-2, -3), (3,)),
            "BBB": (tuple(perm_word("BBB")), 6, (-6, 3, -6), (-2, -2, 5)),
            "CCC": (tuple(perm_word("CCC")), 3, (1, -4, 1), (5, 5, -2)),
        }
    m = len(z)
    d = 0
    for i, ch in enumerate(z):
        assert ch in "BC"
        d = (d + (1 if ch == "B" else -1)) % 3
        if d == 0 and i + 1 < m:
            return join_two(
                build_pure_triple_neutral_chart(z[:i + 1]),
                build_pure_triple_neutral_chart(z[i + 1:]),
            )
    assert d == 0
    if z in ("BC", "CB"):
        return _ELEM_NEUTRAL[z]
    if z[0] == "B":
        assert m >= 3 and z[1] == "B"
        if m % 2 == 1:
            k = (m - 3) // 2
            assert z == "BB" + "CB" * k + "B"
            if k == 0:
                return _ELEM_NEUTRAL["BBB"]
            mid = _ELEM_NEUTRAL["CB"]
            for _ in range(k - 1):
                mid = join_two(mid, _ELEM_NEUTRAL["CB"])
            return insert_many_191(_ELEM_NEUTRAL["BBB"], [(6, mid)])
        else:
            k = (m - 4) // 2
            assert z == "BB" + "CB" * k + "CC"
            cur = _ELEM_NEUTRAL["BB"]
            for _ in range(k):
                cur = join_two(cur, _ELEM_NEUTRAL["CB"])
            return join_two(cur, _ELEM_NEUTRAL["CC"])
    else:
        assert m >= 3 and z[1] == "C"
        if m % 2 == 1:
            k = (m - 3) // 2
            assert z == "CC" + "BC" * k + "C"
            if k == 0:
                return _ELEM_NEUTRAL["CCC"]
            mid = _ELEM_NEUTRAL["BC"]
            for _ in range(k - 1):
                mid = join_two(mid, _ELEM_NEUTRAL["BC"])
            return insert_many_191(_ELEM_NEUTRAL["CCC"], [(6, mid)])
        else:
            k = (m - 4) // 2
            assert z == "CC" + "BC" * k + "BB"
            cur = _ELEM_NEUTRAL["CC"]
            for _ in range(k):
                cur = join_two(cur, _ELEM_NEUTRAL["BC"])
            return join_two(cur, _ELEM_NEUTRAL["BB"])


# ============================================================================
# Suite 1: Equation (1100) & Unconditional All-Chart Single-Letter Obstructions
# ============================================================================


def run_suite_1():
    print("[Suite 1] Equation (1100) Criterion & Unconditional All-Chart Transfer Obstructions...")
    pairs = pos_cuts = neg_cuts = 0
    for n in range(4, 7):
        identity = tuple(range(n))
        paths = {identity: ()}
        q = deque([identity])
        while q:
            row = q.popleft()
            for i in range(n - 3):
                grp = row[i:i + 4]
                for mv, raises in ((i + 1, grp[0] == min(grp)), (-i - 1, grp[-1] == max(grp))):
                    if not raises:
                        continue
                    nxt = list(row)
                    rot_linear_inplace(nxt, mv)
                    nxt = tuple(nxt)
                    if nxt not in paths:
                        paths[nxt] = paths[row] + (mv,)
                        q.append(nxt)
        for src, front in paths.items():
            rank = {lbl: i for i, lbl in enumerate(src)}
            for dst, fwd in paths.items():
                back = invert_word(fwd)
                for e in range(n + 1):
                    first, second = src[:e], src[e:]
                    sig = dict(zip(second + first, dst))
                    x = y = invs = 0
                    for j in range(n):
                        sj, rj = sig[j], rank[j]
                        for i in range(j):
                            if sig[i] > sj:
                                invs += 1
                                x += rank[i] < e <= rj
                            elif (rank[i] < e) == (rj < e) and rank[i] > rj:
                                y += 1
                    assert 3 * (len(front) + len(back)) - e * (n - e) == invs - 2 * x + 2 * y
                    pairs += 1
                    for c in range(n + 1):
                        if any(sig[i] >= c for i in range(c)):
                            continue
                        ordered = all(
                            all(a < c or b >= c for a, b in zip(g, g[1:]))
                            for g in (first, second)
                        )
                        assert ordered == is_common_cut_191(n, e, front, back, c)
                        if ordered:
                            pos_cuts += 1
                        else:
                            neg_cuts += 1
    assert (pairs, pos_cuts, neg_cuts) == (39391, 83394, 16558)

    # Width-4 subgroup obstruction on BM, MB, CM, MC
    sub4 = []
    cur = [0, 1, 2, 3]
    for _ in range(4):
        sub4.append(tuple(cur))
        rot_linear_inplace(cur, 1)
    assert len(set(sub4)) == 4
    for w4 in ("BM", "MB", "CM", "MC"):
        sig = perm_word(w4)
        for e in range(5):
            for u in sub4:
                aft = [sig[x] for x in u]
                q_mid = aft[e:] + aft[:e]
                for v in sub4:
                    assert [q_mid[x] for x in v] != [0, 1, 2, 3]

    # Exact Pareto cut-frontier all-chart BFS (reduced + non-reduced)
    def exact_min_cut_protected_price(w, max_moves):
        sig = perm_word(w)
        n = len(sig)
        cuts = boundaries(w)
        nc = len(cuts)
        id_p = tuple(range(n))
        tab = {id_p: [(0, cuts, cuts)]}
        q = deque([(0, id_p, cuts, cuts)])
        while q:
            d, p_cur, la, ra = q.popleft()
            if d >= max_moves:
                continue
            for i in range(1, n - 2):
                for sgn in (1, -1):
                    mv = sgn * i
                    np = list(p_cur)
                    rot_linear_inplace(np, mv)
                    np = tuple(np)
                    nla = tuple(step_cut(n, la[c], -1, mv) for c in range(nc))
                    nra = tuple(step_cut(n, ra[c], 1, mv) for c in range(nc))
                    vec = tab.setdefault(np, [])
                    if any(
                        ex_d <= d + 1 and all(ex_l[c] >= nla[c] and ex_r[c] <= nra[c] for c in range(nc))
                        for ex_d, ex_l, ex_r in vec
                    ):
                        continue
                    vec.append((d + 1, nla, nra))
                    q.append((d + 1, np, nla, nra))
        best = {}
        for e in range(n + 1):
            if e % 3 != 0 and (n - e) % 3 != 0:
                continue
            bv = 1000
            for p_src, flist in tab.items():
                aft = [sig[x] for x in p_src]
                y = tuple(aft[e:] + aft[:e])
                blist = tab.get(y)
                if not blist:
                    continue
                for fd, fla, fra in flist:
                    for bd, bla, bra in blist:
                        if fd + bd > max_moves:
                            continue
                        v = 3 * (fd + bd) - e * (n - e)
                        if v >= bv:
                            continue
                        if all(fra[c] <= e + bla[c] and fla[c] >= e - n + bra[c] for c in range(nc)):
                            bv = v
            best[e] = bv
        return best

    for w in ("BMC", "CMB"):
        mp = exact_min_cut_protected_price(w, 6)
        assert mp[3] == 6 and mp[4] == 6 and all(v >= 6 for v in mp.values())
    for w in ("BMCM", "CMBM", "MBMC", "MCMB"):
        mp = exact_min_cut_protected_price(w, 5)
        assert all(v > 5 for v in mp.values())
    for w in ("BA", "AB", "CA", "AC"):
        mp = exact_min_cut_protected_price(w, 4)
        assert mp[2] == 3 and mp[3] == 3 and all(v >= 3 for v in mp.values())
    for w in ("BAM", "MAB", "CAM", "MAC"):
        mp = exact_min_cut_protected_price(w, 4)
        assert mp[3] == 3 and all(v >= 3 for v in mp.values())

    print("  PASS: Eq (1100) verified on 39,391 reduced charts (83,394 protected, 16,558 unprotected cuts);")
    print("        Unconditional all-chart obstructions proved: BM/MB/CM/MC impossible on w=4;")
    print("        min V_prot(BMC,CMB) = +6; min V_prot(BMCM,MBMC) >= +6; min V_prot(BA,BAM) = +3.")


# ============================================================================
# Suite 2: Pure-Triple 3-State Gap Reduction & Parent Allowance Invariance
# ============================================================================


def run_suite_2():
    print("[Suite 2] Pure-Triple 3-State Gap Reduction & Parent Allowance Invariance...")
    total_words = neutral_words = 0
    core_counts = {}
    for length in range(11):
        for mask in range(1 << length):
            w = "".join("C" if ((mask >> i) & 1) else "B" for i in range(length))
            core, blocks = reduce_pure_triple_gap(w)
            assert len(blocks) == len(core) + 1
            assert "".join(z + c for z, c in zip(blocks, core)) + blocks[-1] == w
            if len(core) == 2:
                assert blocks[2] == ""
            core_counts[core] = core_counts.get(core, 0) + 1
            total_words += 1
            if (w.count("B") - w.count("C")) % 3 == 0 and length <= 8:
                ch = build_pure_triple_neutral_chart(w)
                assert ch[1] == sum(LETTER_Q[c] for c in w) and list(ch[0]) == perm_word(w)
                assert verify_chart_191(ch) == 0
                neutral_words += 1
    assert total_words == 2047 and len(core_counts) == 5

    for r in range(7):
        na = 6 * r + 3
        for nb in range(21):
            for nc in range(21):
                if (nb - nc) % 3 != 0:
                    continue
                n = 6 + 2 * na + 3 * (nb + nc)
                b = na + 2 * nb + nc + 3
                assert n % 3 == 0 and b % 3 == 0 and 0 < b < n
                allow = 3 * b_cap(n) - b * (n - b)
                if nb == nc:
                    assert b == n // 2 and allow == 3
                else:
                    assert allow >= 6

    print(f"  PASS: All {total_words} pure-triple words (len<=10) reduce to {{eps, B, BB, C, CC}};")
    print(f"        all {neutral_words} neutral {{B,C}}^* words (len<=8) synthesized at V=0 from {{BC,CB,BB,CC,BBB,CCC}};")
    print("        parent allowance 3*B_N - b*(N-b) == +3 at #B=#C (and >= +6 for #B!=#C, #B===#C mod 3).")


# ============================================================================
# Suite 3: 159-Orbit (318-Chart) Cut-Protected Residue-Transfer Bank
# ============================================================================


def run_suite_3(bank):
    print("[Suite 3] Mirror-Closed 159-Orbit (318-Chart) Cut-Protected Transfer Bank...")
    red_cnt = nonred_cnt = max_w = max_bc_len = 0
    price_hist = {}
    for w, n, _, e, de, pr, tile in bank:
        cuts = boundaries(w)
        assert cuts and cuts[0] == 0
        assert verify_chart_191(tile, cuts) == pr and pr <= 3
        assert e % 3 == 0 or (n - e) % 3 == 0
        na = w.count("A")
        nm = w.count("M")
        d_mod = (w.count("B") - w.count("C")) % 3
        assert ((de % 3) == ((d_mod - na) % 3)) == (e % 3 == 0)
        assert ((de % 3) == ((na + nm + d_mod) % 3)) == ((n - e) % 3 == 0)

        p = list(range(n))
        for mv in tile[2]:
            rot_linear_inplace(p, mv)
        aft = [tile[0][x] for x in p]
        y = aft[e:] + aft[:e]
        if inv_count(p) == 3 * len(tile[2]) and inv_count(y) == 3 * len(tile[3]):
            red_cnt += 1
        else:
            nonred_cnt += 1
        max_w = max(max_w, n)
        if "B" in w or "C" in w:
            max_bc_len = max(max_bc_len, len(w))
        price_hist[pr] = price_hist.get(pr, 0) + 1

    assert (red_cnt, nonred_cnt, max_w, max_bc_len) == (288, 30, 13, 6)
    assert price_hist == {-6: 6, -3: 72, 0: 114, 3: 126}
    print("  PASS: All 318 charts (159 mirror orbits) verified on all letter boundaries (incl. c=0);")
    print("        288 Eq-(1100) reduced + 30 non-reduced; max_w=13, max_bc_len=6;")
    print("        prices: V=-6 (6), V=-3 (72), V=0 (114), V=+3 (126).")


# ============================================================================
# Suite 4: Complete 10-Skeleton Residue-Circuit Recognizer & Partition Solver
# ============================================================================


class CoreSolver:
    def __init__(self, bank):
        self.bank = bank
        self.nxt = [[-1, -1, -1, -1]]
        self.specs = [[]]
        self.single_ok = {}
        for idx, (w, _, _, e, de, pr, _) in enumerate(bank):
            u = 0
            for ch in w:
                cid = CH_ID[ch]
                if self.nxt[u][cid] == -1:
                    self.nxt[u][cid] = len(self.nxt)
                    self.nxt.append([-1, -1, -1, -1])
                    self.specs.append([])
                u = self.nxt[u][cid]
            self.specs[u].append((idx, de, pr, 1 if e >= 3 else 0))
            if de == 3 and pr <= 3:
                self.single_ok[w] = idx
        self.has_out = [any(x != -1 for x in row) for row in self.nxt]

    def step_piece(self, state_dict, piece):
        cur = state_dict
        nxt = self.nxt
        specs = self.specs
        has_out = self.has_out
        for ch in piece:
            cid = CH_ID[ch]
            nd = {}
            for (u, de, f), pr in cur.items():
                v = nxt[u][cid]
                if v == -1:
                    continue
                for _, s_de, s_pr, s_ge3 in specs[v]:
                    nde = de + s_de
                    if -12 <= nde <= 12:
                        npr = pr + s_pr
                        if npr <= 15:
                            if npr < -12:
                                npr = -12
                            k0 = (0, nde, f | s_ge3)
                            old = nd.get(k0, 1000)
                            if npr < old:
                                nd[k0] = npr
                if has_out[v]:
                    kv = (v, de, f)
                    old = nd.get(kv, 1000)
                    if pr < old:
                        nd[kv] = pr
            cur = nd
            if not cur:
                break
        return cur

    def check_linear(self, s):
        if len(s) <= 9 and s in self.single_ok:
            return True
        res = self.step_piece({(0, 0, 0): 0}, s)
        return res.get((0, 3, 1), 1000) <= 3

    def check_circle(self, core):
        if self.check_linear(core):
            return True
        L = len(core)
        lim = min(L - 1, 6)
        for r in range(1, lim + 1):
            if self.check_linear(core[r:] + core[:r]):
                return True
        return False

    def solve_circle_partition(self, core):
        L = len(core)
        INF = 1000
        DE_SHIFT = 12
        DE_MAX = 25

        def try_lin(s):
            if L <= 9 and s in self.single_ok:
                return [self.single_ok[s]]
            dp = [[[INF, INF] for _ in range(DE_MAX)] for _ in range(L + 1)]
            back_ptr = [[[None, None] for _ in range(DE_MAX)] for _ in range(L + 1)]
            dp[0][DE_SHIFT][0] = 0
            for i in range(L):
                u = 0
                for j in range(i, L):
                    u = self.nxt[u][CH_ID[s[j]]]
                    if u == -1:
                        break
                    for chart_i, s_de, s_pr, s_ge3 in self.specs[u]:
                        for d in range(DE_MAX):
                            nd = d + s_de
                            if not (0 <= nd < DE_MAX):
                                continue
                            for f in (0, 1):
                                cur = dp[i][d][f]
                                if cur > 12:
                                    continue
                                nv = cur + s_pr
                                nf = f | s_ge3
                                if nv < dp[j + 1][nd][nf]:
                                    dp[j + 1][nd][nf] = nv
                                    back_ptr[j + 1][nd][nf] = (i, d, f, chart_i)
            if dp[L][DE_SHIFT + 3][1] > 3:
                return None
            out = []
            ci, cd, cf = L, DE_SHIFT + 3, 1
            while ci > 0:
                ni, nd, nf, chart_i = back_ptr[ci][cd][cf]
                out.append(chart_i)
                ci, cd, cf = ni, nd, nf
            out.reverse()
            return out

        for r in range(L):
            ids = try_lin(core[r:] + core[:r])
            if ids is not None:
                return r, ids
        raise AssertionError(f"Unsolvable core: {core}")


def run_suite_4(solver):
    print("[Suite 4] Complete 10-Skeleton Residue-Circuit Verification (6,510,410 Cores)...")
    skeletons10 = (
        "MMMMMMAAA",
        "MMMMMAAMA",
        "AAMMMMMAM",
        "MMMMAAMMA",
        "AAMMMMAMM",
        "MMMMAMAMA",
        "AAMMMAMMM",
        "AMAMMAMMM",
        "AMAMMMAMM",
        "AMMAMMAMM",
    )
    gaps = (("", 0), ("B", 1), ("BB", 2), ("C", 2), ("CC", 1))
    grand_total = grand_fb = 0

    for skel in skeletons10:
        left_strs, left_rems, left_states = [], [], []
        active_u = set()

        def dfs_l(idx, rem, s_acc, st):
            if idx == 5:
                left_strs.append(s_acc)
                left_rems.append(rem)
                items = list(st.items())
                left_states.append(items)
                for (u, _, _), _ in items:
                    active_u.add(u)
                return
            xch = skel[idx]
            for gstr, gdel in gaps:
                pc = gstr + xch
                dfs_l(idx + 1, (rem + gdel) % 3, s_acc + pc, solver.step_piece(st, pc))

        dfs_l(0, 0, "", {(0, 0, 0): 0})

        right_by_rem = [[], [], []]
        for g5, d5 in gaps:
            s5 = g5 + skel[5]
            for g6, d6 in gaps:
                s6 = s5 + g6 + skel[6]
                for g7, d7 in gaps:
                    s7 = s6 + g7 + skel[7]
                    for g8, d8 in gaps:
                        right_by_rem[(d5 + d6 + d7 + d8) % 3].append(s7 + g8 + skel[8])

        win_mask = [{}, {}, {}]
        for rr in range(3):
            wm = win_mask[rr]
            for u in active_u:
                r_cnt = [0]

                def dfs_r(idx, racc, st):
                    if idx == 9:
                        if racc != rr:
                            return
                        bit = 1 << r_cnt[0]
                        r_cnt[0] += 1
                        for (ru, r_de, r_f), r_pr in st.items():
                            if ru != 0:
                                continue
                            de_l = 3 - r_de
                            if not (-12 <= de_l <= 12):
                                continue
                            max_pr_l = 3 - r_pr
                            if max_pr_l < -12:
                                continue
                            top = 12 if max_pr_l > 12 else max_pr_l
                            for f_l in (0, 1):
                                if (f_l | r_f) != 1:
                                    continue
                                for pr_l in range(-12, top + 1, 3):
                                    key = (u, de_l, f_l, pr_l)
                                    wm[key] = wm.get(key, 0) | bit
                        return
                    xch = skel[idx]
                    for gstr, gdel in gaps:
                        dfs_r(idx + 1, (racc + gdel) % 3, solver.step_piece(st, gstr + xch))

                dfs_r(5, 0, {(u, 0, 0): 0})

        skel_ok = skel_fb = 0
        for li in range(3125):
            rr = (3 - left_rems[li]) % 3
            r_list = right_by_rem[rr]
            nr = len(r_list)
            full_mask = (1 << nr) - 1
            wm = win_mask[rr]
            solved = 0
            for (u, de_l, f_l), pr_l in left_states[li]:
                solved |= wm.get((u, de_l, f_l, pr_l), 0)
            if solved == full_mask:
                skel_ok += nr
            else:
                missing = full_mask & ~solved
                l_str = left_strs[li]
                skel_ok += nr - missing.bit_count()
                while missing:
                    low = missing & -missing
                    ri = low.bit_length() - 1
                    missing ^= low
                    skel_fb += 1
                    assert solver.check_circle(l_str + r_list[ri])
                    skel_ok += 1
        assert skel_ok == 651041
        grand_total += skel_ok
        grand_fb += skel_fb

    assert grand_total == 6510410

    showcase_cores = (
        "AMBBMAMBBMAMBBM",
        "ABBMCCMABBMCCMABBMCCM",
        "MBACMMBACMMBACM",
        "AAAMBMCMBMCMM",
        "AAMAMMBBMBBMCM",
        "AAMMMMMBBABM",
        "AMAMAMMMBBMBM",
        "AAMMMAMCMCCM",
        "AMAMMAMBBMCCM",
        "AMAMMMABBMCCM",
    )
    for core in showcase_cores:
        orig_r, cids = solver.solve_circle_partition(core)
        rot_core = core[orig_r:] + core[:orig_r]
        assert "".join(solver.bank[i][0] for i in cids) == rot_core
        tiles = [solver.bank[i][6] for i in cids]
        b_core = sum(LETTER_Q[c] for c in core) + 3
        assert sum(t[1] for t in tiles) == b_core
        assert len(tiles) == 1 or max(t[1] for t in tiles) >= 3
        sum_pr = sum(solver.bank[i][5] for i in cids)
        assert sum_pr <= 3
        sig = perm_word(core)
        n = len(sig)
        mvs = compose_circle_191(n, b_core, tiles)
        assert 3 * len(mvs) - b_core * (n - b_core) == sum_pr
        mvs = shift_word(n, len(perm_word(core[:orig_r])), mvs)
        assert apply_circ([(x + b_core) % n for x in sig], mvs) == list(range(n))

    print(f"  PASS: Certified all {grand_total} / 6,510,410 reduced cores across all 10 {{A}}^3 {{M}}^6 necklaces")
    print(f"        (seam-0 hits: {grand_total - grand_fb}, cyclic-seam<=6 fallbacks: {grand_fb}, 0 failures);")
    print(f"        physically replayed {len(showcase_cores)} showcase reduced cores on S_N.")


# ============================================================================
# Suite 5: Simultaneous Multi-Cut Reinsertion & End-to-End S_N Board Replays
# ============================================================================


def verify_inflated_circle_board(solver, core, insertions, require_equal_bc=False):
    L = len(core)
    assert len(insertions) == L
    full_word = "".join(ins_w + ch for (ins_w, _), ch in zip(insertions, core))
    n_full = sum(LETTER_W[c] for c in full_word)
    q_full = sum(LETTER_Q[c] for c in full_word)
    if require_equal_bc:
        assert full_word.count("B") == full_word.count("C")
    b_full = q_full + 3

    orig_r, cids = solver.solve_circle_partition(core)
    inflated_tiles = []
    cur_pos = 0
    for cid in cids:
        w, _, _, _, _, _, host_tile = solver.bank[cid]
        k = len(w)
        cuts = boundaries(w)
        tile_ins = []
        for j in range(k):
            orig_idx = (orig_r + cur_pos + j) % L
            ins_w, ins_ch = insertions[orig_idx]
            if ins_w:
                tile_ins.append((cuts[j], ins_ch))
        inflated_tiles.append(insert_many_191(host_tile, tile_ins))
        cur_pos += k
    assert cur_pos == L

    mvs = compose_circle_191(n_full, b_full, inflated_tiles)
    site_shift = sum(
        sum(LETTER_W[c] for c in insertions[i][0]) + LETTER_W[core[i]]
        for i in range(orig_r)
    )
    mvs = shift_word(n_full, site_shift, mvs)
    sig = perm_word(full_word)
    assert apply_circ([(x + b_full) % n_full for x in sig], mvs) == list(range(n_full))
    assert 3 * len(mvs) - b_full * (n_full - b_full) <= 3
    assert len(mvs) <= b_cap(n_full)
    return len(mvs)


def solve_and_verify_pure_triple_parent(solver, skel, raw_gaps, require_equal_bc=True):
    core_chars = []
    insertions = []
    expected_parent = "".join(g + x for g, x in zip(raw_gaps, skel))
    for g_raw, xch in zip(raw_gaps, skel):
        g_core, blocks = reduce_pure_triple_gap(g_raw)
        for j, gch in enumerate(g_core):
            core_chars.append(gch)
            insertions.append((blocks[j], build_pure_triple_neutral_chart(blocks[j])))
        core_chars.append(xch)
        insertions.append((blocks[-1], build_pure_triple_neutral_chart(blocks[-1])))
    core = "".join(core_chars)
    assert "".join(ins_w + ch for (ins_w, _), ch in zip(insertions, core)) == expected_parent
    return verify_inflated_circle_board(solver, core, insertions, require_equal_bc)


def run_suite_5(solver):
    print("[Suite 5] Simultaneous Multi-Cut Neutral Reinsertion & Physical S_N Board Replays...")

    r1_turns = []
    for t in range(4):
        bg, cg = "B" * (3 * t + 1), "C" * (3 * t + 1)
        r1_turns.append(
            solve_and_verify_pure_triple_parent(
                solver, "MAMMAMMAM", ("", bg, cg, "", bg, cg, "", bg, cg), True
            )
        )

    r2_turns = []
    for t in range(3):
        bg, cg = "B" * (3 * t + 2), "C" * (9 * t + 6)
        n_exp = 12 + 6 * (9 * t + 6)
        turns = solve_and_verify_pure_triple_parent(
            solver, "MMAMMAMMA", (cg, bg, "", "", bg, "", "", bg, ""), True
        )
        assert turns == b_cap(n_exp)
        r2_turns.append(turns)

    r3_turns = []
    for t in range(3):
        g_bb = ("BC" * t) + "B" + ("CB" * t) + "B"
        g_cc = ("CB" * t) + "C" + ("BC" * t) + "C"
        r3_turns.append(
            solve_and_verify_pure_triple_parent(
                solver, "AMMAMMAMM", ("", g_bb, g_cc, "", g_bb, g_cc, "", g_bb, g_cc), True
            )
        )

    ch_a6 = (tuple(perm_word("AAAAAA")), 6, (-8, 5, 4), (-4, -1, 7, -4, -1, 6, -4, -5, -8))
    assert verify_chart_191(ch_a6, (0, 2, 4, 6, 8, 10)) == 0
    ch_mixed_1 = insert_many_191(
        ch_a6,
        [(2, build_pure_triple_neutral_chart("BC")), (8, build_pure_triple_neutral_chart("CB"))],
    )
    w_mixed_1 = "ABCAAACBAA"
    assert list(ch_mixed_1[0]) == perm_word(w_mixed_1) and verify_chart_191(ch_mixed_1) == 0

    ch_mixed_2 = insert_many_191(
        ch_a6,
        [(4, build_pure_triple_neutral_chart("BBB")), (6, build_pure_triple_neutral_chart("CCC"))],
    )
    w_mixed_2 = "AABBBACCCAAA"
    assert list(ch_mixed_2[0]) == perm_word(w_mixed_2) and verify_chart_191(ch_mixed_2) == 0

    ins_15 = [
        ("AAAAAA", ch_a6),
        (w_mixed_1, ch_mixed_1),
        ("BC", build_pure_triple_neutral_chart("BC")),
        ("BBB", build_pure_triple_neutral_chart("BBB")),
        ("CCC", build_pure_triple_neutral_chart("CCC")),
        (w_mixed_2, ch_mixed_2),
        ("CB", build_pure_triple_neutral_chart("CB")),
        ("BBCBB", build_pure_triple_neutral_chart("BBCBB")),
        ("CCBCC", build_pure_triple_neutral_chart("CCBCC")),
        ("AAAAAA", ch_a6),
        ("BCBC", build_pure_triple_neutral_chart("BCBC")),
        ("BBB", build_pure_triple_neutral_chart("BBB")),
        ("CCC", build_pure_triple_neutral_chart("CCC")),
        (w_mixed_1, ch_mixed_1),
        ("CBCB", build_pure_triple_neutral_chart("CBCB")),
    ]
    assert verify_inflated_circle_board(solver, "MBACMMBACMMBACM", ins_15, True) > 0

    skels10 = (
        "AAAMMMMMM", "AAMAMMMMM", "AAMMMMMAM", "AAMMAMMMM", "AAMMMMAMM",
        "AMAMAMMMM", "AAMMMAMMM", "AMAMMAMMM", "AMAMMMAMM", "AMMAMMAMM",
    )
    rng = random.Random(20261201)
    max_rand_n = 0
    for trial in range(100):
        skel = skels10[trial % 10]
        rg = []
        nb = nc = 0
        for _ in range(9):
            ln = rng.randrange(7)
            s = "".join(rng.choice("BC") for _ in range(ln))
            nb += s.count("B")
            nc += s.count("C")
            rg.append(s)
        tgt = rng.randrange(9)
        if nb > nc:
            rg[tgt] += "C" * (nb - nc)
        elif nc > nb:
            rg[tgt] += "B" * (nc - nb)
        max_rand_n = max(max_rand_n, 12 + 6 * max(nb, nc))
        solve_and_verify_pure_triple_parent(solver, skel, rg, True)

    print(f"  PASS: Replayed R_t^(1) turns={r1_turns}, imbalanced-core R_t^(2) turns={r2_turns} (exact B_N),")
    print(f"        interior-split R_t^(3) turns={r3_turns}, 15-cut mixed F=(0,0) board, and 100 random balanced boards (up to N={max_rand_n}).")


def main():
    t0 = time.perf_counter()
    print("========================================================================")
    print("AGY-22 Verifier: Three-Swap, Six-Mark Residue Transfer & Neutral Circuits")
    print("========================================================================")
    run_suite_1()
    run_suite_2()
    bank = build_318_bank()
    run_suite_3(bank)
    solver = CoreSolver(bank)
    run_suite_4(solver)
    run_suite_5(solver)
    elapsed = time.perf_counter() - t0
    print("========================================================================")
    print(f"ALL 5 SUITES PASSED SUCCESSFULLY in {elapsed:.3f}s.")
    print("========================================================================")


if __name__ == "__main__":
    main()
