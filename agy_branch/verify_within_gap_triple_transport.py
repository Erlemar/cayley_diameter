#!/usr/bin/env python3
"""Standalone Python Verifier for Task AGY-25:
Guarded Within-Gap Triple-Interval Transport, Unconditional Equation (1108) &
Cut-Protection Obstructions, Two-Sided Mark-Cloud Algebra, and the
334,770,724-Core Arbitrary Left/Right Seam-Choice Six-Mark Theorem.

Run:
    python3 -B -W error verify_within_gap_triple_transport.py
"""

from __future__ import annotations

import itertools
import time
from typing import Dict, List, Optional, Sequence, Set, Tuple

INF = 63
MENU_MIN_D = -6
MENU_MAX_D = 9
MENU_ND = MENU_MAX_D - MENU_MIN_D + 1


def ch_id(c: str) -> int:
    return 0 if c == "A" else (1 if c == "B" else (2 if c == "C" else 3))


def letter_q(c: str) -> int:
    return 1 if (c == "A" or c == "C") else (2 if c == "B" else 0)


def letter_w(c: str) -> int:
    return 2 if c == "A" else (3 if (c == "B" or c == "C") else 1)


def word_q(w: str) -> int:
    return sum(letter_q(c) for c in w)


def word_w(w: str) -> int:
    return sum(letter_w(c) for c in w)


def fiber_f(w: str) -> Tuple[int, int]:
    a = d = 0
    for c in w:
        if c == "A":
            a = (a + 1) % 6
        elif c == "B":
            d = (d + 1) % 3
        elif c == "C":
            d = (d + 2) % 3
    return a, d


def f9_id(w: str) -> int:
    a = d = 0
    for c in w:
        if c == "A":
            a = (a + 1) % 3
        elif c == "B":
            d = (d + 1) % 3
        elif c == "C":
            d = (d + 2) % 3
    return 3 * a + d


def count_bc_runs(g: str) -> int:
    r = 0
    in_bc = False
    for c in g:
        if c == "B" or c == "C":
            if not in_bc:
                r += 1
                in_bc = True
        else:
            in_bc = False
    return r


def cap_b_n(n: int) -> int:
    assert n == 9 or n >= 11
    return (n * n + 15) // 12


def perm_word(w: str) -> List[int]:
    p: List[int] = []
    for c in w:
        s = len(p)
        if c == "A":
            p.extend((s + 1, s))
        elif c == "B":
            p.extend((s + 1, s + 2, s))
        elif c == "C":
            p.extend((s + 2, s, s + 1))
        elif c == "M":
            p.append(s)
        else:
            raise AssertionError(f"bad letter {c}")
    return p


def boundaries(w: str) -> List[int]:
    cuts: List[int] = []
    s = 0
    for c in w:
        cuts.append(s)
        s += letter_w(c)
    return cuts


def rot_linear_inplace(p: List[int], mv: int) -> None:
    s = abs(mv) - 1
    assert 0 <= s and s + 4 <= len(p)
    if mv > 0:
        p[s], p[s + 1], p[s + 2], p[s + 3] = p[s + 1], p[s + 2], p[s + 3], p[s]
    else:
        p[s], p[s + 1], p[s + 2], p[s + 3] = p[s + 3], p[s], p[s + 1], p[s + 2]


def apply_circ(p_in: Sequence[int], mvs: Sequence[int]) -> List[int]:
    p = list(p_in)
    n = len(p)
    for mv in mvs:
        s = (abs(mv) - 1) % n
        i0, i1, i2, i3 = s, (s + 1) % n, (s + 2) % n, (s + 3) % n
        if mv > 0:
            p[i0], p[i1], p[i2], p[i3] = p[i1], p[i2], p[i3], p[i0]
        else:
            p[i0], p[i1], p[i2], p[i3] = p[i3], p[i0], p[i1], p[i2]
    return p


def invert_word(w: Sequence[int]) -> List[int]:
    return [-m for m in reversed(w)]


def shift_word(n: int, off: int, w: Sequence[int]) -> List[int]:
    out: List[int] = []
    for mv in w:
        st = ((abs(mv) - 1 + off) % n) + 1
        out.append(st if mv > 0 else -st)
    return out


def step_cut(n: int, cut: int, direction: int, mv: int) -> int:
    ins = (cut - abs(mv) + 1) % n
    if ins < 1 or ins > 3:
        return cut
    if mv > 0:
        return cut + (4 - ins if direction > 0 else -1)
    return cut + (1 if direction > 0 else -ins)


# ============================================================================
# Two-Part (191) Charts, Simultaneous Insertion (121), & Scheduling (1091)
# ============================================================================

Chart191 = Tuple[List[int], int, List[int], List[int]]


def is_common_cut_191(n: int, b: int, front: Sequence[int], back: Sequence[int], dc: int) -> bool:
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


def verify_chart_191(ch: Chart191, req_cuts: Sequence[int] = ()) -> int:
    sig, e, front, back = ch
    n = len(sig)
    assert 0 <= e <= n
    p = list(range(n))
    for mv in front:
        assert 1 <= abs(mv) <= n - 3
        rot_linear_inplace(p, mv)
    aft = [sig[p[i]] for i in range(n)]
    q = aft[e:] + aft[:e]
    for mv in back:
        assert 1 <= abs(mv) <= n - 3
        rot_linear_inplace(q, mv)
    assert q == list(range(n))
    for dc in req_cuts:
        assert is_common_cut_191(n, e, front, back, dc)
    return 3 * (len(front) + len(back)) - e * (n - e)


def exchange_blocks(start: int, a: int, b: int, size: int) -> List[int]:
    if a == 0 or b == 0:
        return []
    out: List[int] = []
    if b % 3 == 0:
        for off in range(0, b, 3):
            for head in range(a - 1, -1, -1):
                out.append(((start + off + head) % size) + 1)
    elif a % 3 == 0:
        for off in range(a - 3, -1, -3):
            for head in range(b):
                out.append(-(((start + off + head) % size) + 1))
    else:
        raise AssertionError("unaligned exchange_blocks")
    return out


def join_two(left: Chart191, right: Chart191) -> Chart191:
    lsig, le, lf, lb = left
    rsig, re, rf, rb = right
    n, h = len(lsig), len(rsig)
    assert ((n - le) % 3 == 0 or re % 3 == 0) and ((h - re) % 3 == 0 or le % 3 == 0)
    size = n + h
    first = list(lf) + shift_word(size, n, rf) + exchange_blocks(le, n - le, re, size)
    second = exchange_blocks(n - le, h - re, le, size) + list(lb) + shift_word(size, n, rb)
    sig = list(lsig) + [n + v for v in rsig]
    return (sig, le + re, first, second)


def embedded_slot(n: int, cuts: Sequence[int], i: int) -> int:
    return i + 3 * sum(1 + (i - d) // n for d in cuts)


def packet_starts_one(n: int, packets: Sequence[Tuple[int, int]], cuts: Sequence[int]) -> List[int]:
    starts = [0] * len(cuts)
    residues = sorted({d % n for d in cuts})
    for res in residues:
        grp = [j for j, d in enumerate(cuts) if d % n == res]
        grp.sort(key=lambda j: (-cuts[j], packets[j][1], j))
        gsz = len(grp)
        for k, j in enumerate(grp):
            starts[j] = embedded_slot(n, cuts, cuts[j]) - 3 * (gsz - k)
    return starts


def rotate_unwrapped(w: List[int], mv: int) -> None:
    n = len(w)
    i = abs(mv) - 1
    a = [w[(i + k) % n] + ((i + k) // n) * n for k in range(4)]
    res = [a[1], a[2], a[3], a[0]] if mv > 0 else [a[3], a[0], a[1], a[2]]
    for k in range(4):
        j = i + k
        w[j % n] = res[k] - (j // n) * n


def stage_one_interval(
    n: int,
    packets: Sequence[Tuple[int, int]],
    before: Sequence[int],
    after: Sequence[int],
    mv: int = 0,
) -> List[int]:
    size = n + 3 * len(packets)
    w = [0] * size
    lengths = [0] * size
    old_src = [embedded_slot(n, before, i) for i in range(n)]
    old_dst = [embedded_slot(n, after, i) for i in range(n)]
    p_src = packet_starts_one(n, packets, before)
    p_dst = packet_starts_one(n, packets, after)

    def assign(src: int, dst: int, width: int) -> None:
        lengths[dst % size] = width
        for j in range(width):
            w[(src + j) % size] = dst + j - ((src + j) // size) * size

    start = abs(mv) - 1
    for i in range(n):
        tgt = i
        k = (i - start) % n
        if mv != 0 and k < 4:
            tgt += (3 if k == 0 else -1) if mv > 0 else (-3 if k == 3 else 1)
        assign(old_src[i], old_dst[tgt % n] + (tgt // n) * size, 1)
    for src, dst in zip(p_src, p_dst):
        assign(src, dst, 3)

    res: List[int] = []

    def emit(at: int, sgn: int) -> None:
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


def insert_many_191(tile: Chart191, intervals: Sequence[Tuple[int, Chart191]]) -> Chart191:
    non_empty = sorted([(d, ch) for d, ch in intervals if ch[0]], key=lambda kv: kv[0])
    if not non_empty:
        return tile
    tsig, b, tfront, tback = tile
    n = len(tsig)
    pieces: List[Tuple[int, int, Chart191]] = []
    packets: List[Tuple[int, int]] = []
    extra = added_left = inside_area = inside_len = 0
    for d, inner in non_empty:
        isig, ie, ifr, ibk = inner
        h = len(isig)
        assert 0 <= d < n and (not pieces or pieces[-1][0] < d)
        assert h % 3 == 0 and ie % 3 == 0 and 0 <= ie <= h
        assert is_common_cut_191(n, b, tfront, tback, d)
        pieces.append((d, d + extra, inner))
        packets.extend([(d, -1)] * (ie // 3))
        packets.extend([(d, 1)] * ((h - ie) // 3))
        extra += h
        added_left += ie
        inside_area += ie * (h - ie)
        inside_len += len(ifr) + len(ibk)

    size = n + extra
    offset = b + added_left
    signs = [pk[1] for pk in packets]
    cuts = [pk[0] for pk in packets]
    goals = [pk[0] + (b if pk[1] > 0 else b - n) for pk in packets]

    def advance(word: Sequence[int]) -> List[int]:
        nonlocal cuts
        out: List[int] = []
        for m in word:
            ends: List[int] = []
            outside: List[int] = []
            for j, c_j in enumerate(cuts):
                end_j = step_cut(n, c_j, signs[j], m)
                assert signs[j] * (goals[j] - end_j) >= 0
                ends.append(end_j)
                outside.append(end_j if signs[j] * m > 0 else c_j)
            if cuts != outside:
                out.extend(stage_one_interval(n, packets, cuts, outside))
            out.extend(stage_one_interval(n, packets, outside, ends, m))
            cuts = ends
        return out

    first: List[int] = []
    for _, at, ich in pieces:
        first.extend(shift_word(size, at, ich[2]))
    first.extend(advance(tfront))

    mid = [max(c_j, b) if signs[j] > 0 else min(c_j, b) for j, c_j in enumerate(cuts)]
    if mid != cuts:
        first.extend(stage_one_interval(n, packets, cuts, mid))
        cuts = mid

    second = advance(shift_word(n, b, tback))
    if cuts != goals:
        second.extend(stage_one_interval(n, packets, cuts, goals))
    second = shift_word(size, -offset, second)
    for _, at, ich in pieces:
        second.extend(shift_word(size, at, ich[3]))

    old_idx = [i + sum(len(ich[0]) for d, _, ich in pieces if d <= i) for i in range(n)]
    embedded = list(range(size))
    for i in range(n):
        embedded[old_idx[i]] = old_idx[tsig[i]]
    for _, at, ich in pieces:
        for j, v in enumerate(ich[0]):
            embedded[at + j] = at + v

    cross_area = offset * (size - offset) - b * (n - b) - inside_area
    assert len(first) + len(second) == len(tfront) + len(tback) + inside_len + cross_area // 3
    res: Chart191 = (embedded, offset, first, second)
    assert verify_chart_191(res) == verify_chart_191(tile) + (3 * inside_len - inside_area)
    return res


def schedule_1069(n: int, atoms: Sequence[Tuple[int, int, int]]) -> List[int]:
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

    word: List[int] = []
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


def compose_circle_191(n: int, b: int, tiles: Sequence[Chart191]) -> List[int]:
    assert tiles
    if len(tiles) == 1:
        csig, ce, cf, cb = tiles[0]
        assert len(csig) == n and ce == b
        return list(cf) + shift_word(n, b, cb)
    u_all: List[int] = []
    v_all: List[int] = []
    atoms: List[Tuple[int, int, int]] = []
    off = 0
    for csig, ce, cf, cb in tiles:
        nt = len(csig)
        a_i = nt - ce
        qa, ra = divmod(a_i, 3)
        u_all.extend(shift_word(n, off, cf))
        for j in range(qa):
            atoms.append((off + ce + 3 * j, 3, b - ce))
        for r in range(ra):
            atoms.append((off + ce + 3 * qa + r, 1, b - ce))
        v_all.extend(shift_word(n, (off + b) % n, cb))
        off += nt
    assert off == n
    return u_all + schedule_1069(n, atoms) + v_all


# ============================================================================
# Self-Contained 376-Orbit Guarded Seed Bank + Neutral Lifting Seeds
# ============================================================================

AGY25_SEEDS_376: Tuple[str, ...] = (
    "AAAAA 3 3 5 5 -4 1 -4 1 7 -4 7",
    "AAAAA 4 3 2 1 -4 -4 -1 7 -4 7 -4 3",
    "AAAAAA 6 0 3 2 -5 -6 6 -3 6 -4 9 8 6 5 2",
    "AAAAAB 6 -3 8 -4 9 8 -5 2 7 -5 -6 -5 8 -2 7 -4",
    "AAAAAB 7 -3 6 4 2 9 -7 -8 5 6 5 -7 -2 5 -8 4",
    "AAAAABB 9 -3 9 4 -7 -8 -11 -12 2 5 -8 -9 -5 -2 8 -5 7 -6 11 10 8 7 4",
    "AAAAAM 5 3 0 -4 -5 2 -1 8 -5 7 -5 3 2 -6",
    "AAAAAMA 4 0 3 -6 3 2 8 -6 -7 4 -2 -3 -9 -6 -10",
    "AAAAAMA 6 0 3 2 -5 -6 -5 -2 -6 -3 9 -6 -3 9 -6 -7 -10",
    "AAAAAMB 8 -3 8 6 3 2 -4 -9 -10 7 6 6 9 5 8 -2 -3 6",
    "AAAAAMMA 5 0 5 -6 -8 3 2 -5 8 -6 -7 4 -2 -3 -9 -6 -10 -11",
    "AAAAAMMMA 6 0 14 -4 10 -7 -8 1 11 6 -8 5 -10 4 1 -7 4 -7 -4 -8 11",
    "AAAAB 5 0 4 -6 -7 4 3 6 5 -2 5 -2 1",
    "AAAAB 6 0 3 2 -5 -6 -3 5 -4 8 6 5 2",
    "AAAABA 9 -3 5 2 -5 7 6 -9 -2 -3 6 9 -3 6",
    "AAAABAAM 10 0 2 -11 8 -4 -1 7 -4 -1 10 7 -4 6 -8 6 -3 -9 6 4 13 -10 -11",
    "AAAABB 8 0 5 7 6 -9 3 6 5 -3 8 6 -3 11 9 6 5 2 1",
    "AAAABB 9 0 3 7 6 -9 -4 -1 5 -3 8 6 -4 11 9 6 5 2",
    "AAAABBA 6 -3 8 -2 -4 -6 -7 5 3 -9 -6 10 9 7 -5 -6 -8 12 -10 -2 -11 -13",
    "AAAABBA 10 3 5 6 9 2 5 8 -4 -5 3 8 7 -4 2 -9 7 6 11 -9 -10 -12 -9 -13",
    "AAAABBA 12 3 3 6 9 -12 -2 5 -2 -4 1 -4 -6 9 -7 8 12 11 8 -9",
    "AAAAMA 5 3 0 -4 -5 2 -1 8 -5 8 -5 3 2 -6",
    "AAAAMAA 6 0 4 4 -7 1 4 6 -4 -1 -5 -8 10 9 7 6 4",
    "AAAAMAAB 9 0 4 -11 8 4 7 -5 -6 4 -1 -7 -8 10 -8 6 4 -1 -9 13 -10 7 4 -11",
    "AAAAMAB 5 -3 9 -7 -9 -10 -2 -4 -6 -7 5 3 9 -6 -7 5 -2",
    "AAAAMAMA 5 0 9 -7 -9 -10 8 -4 6 1 -4 -5 -7 -4 -1 10 -7 -4",
    "AAAAMB 6 0 6 8 -5 2 8 -5 -6 -4 7 -5 2 -5 2",
    "AAAAMBAM 9 -3 9 4 -7 -8 -11 -12 2 5 -8 -9 6 5 -2 -7 5 4 -8 11",
    "AAAAMBM 6 0 3 -8 5 4 7 -4 -1 10 7 -4 -1 7 -4 -5 -8",
    "AAAAMM 4 0 1 2 -4 -6 3 -6 -7 4 2",
    "AAAAMMAMMA 7 0 5 -12 -9 2 6 5 -7 10 -8 -4 -5 -8 -9 -11 -12 7 -9 6 3 -9 2 6",
    "AAAAMMMAA 6 0 4 -9 2 -5 -6 -7 -8 -9 6 -3 12 -9 6 -4 12 -9 6 5 2",
    "AAAB 3 3 3 1 -4 1 -4 6 -4 3",
    "AAAB 6 3 1 4 -1 3 -1 4 -5 6",
    "AAABA 5 0 6 -2 -4 -6 -7 5 3 6 5 -7 -2",
    "AAABAA 4 3 1 2 -7 -8 6 -3 10 -8 -9 6 -4 6 5 2",
    "AAABAA 6 3 1 4 -5 -6 4 -1 -7 -8 10 -8 6 3 -1 -9 6 4",
    "AAABAA 7 3 1 5 -4 -1 -5 -6 8 -6 4 -1 -7 4 3 -9 -10 8",
    "AAABAA 9 3 2 6 -9 -2 5 -2 -4 1 -4 -6 9 7 -8 7",
    "AAABAA 10 3 8 -3 5 4 9 -7 8 -10 8 -1 4 -1",
    "AAABBA 8 0 3 2 5 -8 -4 -5 8 -5 3 2 8 -5 11 10 8 -5 8",
    "AAABBAA 9 -3 6 -12 9 5 8 4 7 7 -4 -1 10 7 -4 -1 7 -4 -5 -8 -9 -11 -12",
    "AAABMA 6 0 2 5 4 -4 -1 7 -4 -1 7 -4 -5 -8 -9",
    "AAABMMB 9 -3 4 -9 -10 4 7 -4 -1 6 5 -2 -7 5 4 -8 -9",
    "AAABMMC 8 -3 2 -9 6 6 5 -2 -7 5 4 -1 -8 -9 -10 7 4 2",
    "AAAM 3 3 5 -2 4 -2 1 -3",
    "AAAMAA 3 3 9 -5 -7 -8 6 -2 4 -3 1 -3",
    "AAAMAA 5 3 0 -4 -5 3 -1 8 -5 8 -5 3 2 -6",
    "AAAMAAA 6 0 5 -9 3 2 -5 -6 -5 -2 -6 -3 9 8 -5 8 -5",
    "AAAMAAAM 6 0 14 -2 9 7 6 -3 1 5 -8 5 -3 -11 -8 5 4 -6 9",
    "AAAMAAB 8 -3 11 9 -2 -4 -5 8 -6 7 -10 7 3 6 6 5 -2 9",
    "AAAMAAMA 5 0 2 2 -5 -7 -8 5 -3 -9 -6 11 -9 -10 7 5 4 2",
    "AAAMAAMA 6 0 6 -7 -10 4 -7 1 4 -6 -7 4 10 9 -7 4 -1 -7 4",
    "AAAMAAMMA 6 0 4 -9 2 -5 -6 -7 -8 5 -3 -9 -6 11 -9 -10 7 5 4 2 -12",
    "AAAMAB 6 0 4 -7 -8 5 4 -4 -1 7 -4 -1 6 -4 -5",
    "AAAMAM 4 0 2 -5 2 -4 7 -5 2 -5 2",
    "AAAMAMA 6 3 1 4 -4 -1 -5 -6 3 -1 9 -6 9 -6 4 -7",
    "AAAMAMAA 5 0 2 2 -5 -7 -8 6 -3 -9 -6 11 -9 -10 7 5 4 2",
    "AAAMAMB 9 0 6 3 6 2 5 -8 -9 -2 -3 -5 7 6 -8",
    "AAAMAMBA 9 3 3 8 4 7 -4 -1 -5 -6 4 -1 8 -6 11 9 -6 4 -7 -8 -10 -12",
    "AAAMB 4 3 8 7 -4 6 1 -4 -5 1 -2 -4",
    "AAAMB 7 3 1 5 -1 3 -1 -4 7 5 3",
    "AAAMBA 6 0 9 8 -9 6 -2 -3 5 -8 5 4 6 5 -2",
    "AAAMBB 6 -3 9 -3 -5 -6 4 2 -8 -5 -9 -6 -5 8 -2 -5",
    "AAAMBBA 9 0 2 6 -9 6 -4 -1 6 -3 9 8 6 -4 6 12 11 9 8 5 2",
    "AAAMBM 6 -3 7 6 -2 -3 5 -8 5 4 5 -2",
    "AAAMBMA 4 0 3 -6 3 2 8 -6 -7 5 -2 -3 -9 -6 -10",
    "AAAMMA 4 0 1 2 -4 -5 7 -5 3 2 -6",
    "AAAMMAAA 5 0 3 -8 2 -5 -7 -8 11 -8 6 -3 6 11 -8 5 4 2",
    "AAAMMAAMA 6 0 3 2 -5 -6 -7 -8 -9 6 -3 -5 -10 7 12 -10 -11 8 6 4 2",
    "AAAMMAMA 4 -3 6 -6 -9 3 -6 3 2 9 8 -5 -2 -6",
    "AAAMMAMMAA 7 0 5 -12 2 -9 6 5 9 7 12 -5 10 8 7 6 -2 -3 -9 6 -11 -3 6 -8",
    "AAAMMB 5 -3 6 -2 -4 -6 -7 5 3 6 5 -2",
    "AAAMMMA 5 0 2 2 -5 -4 -5 7 -5 3 2 -6 -8",
    "AAAMMMAAA 6 0 4 -9 2 -5 -6 -7 -8 -9 6 -3 -5 12 -9 7 12 -9 6 4 2",
    "AAB 3 0 3 3 -2 -2 -2",
    "AABA 6 3 7 -4 5 1 4 -6 1 4",
    "AABAA 6 0 4 3 2 -5 -6 4 -2 -3 7 6 -8",
    "AABAMM 6 -3 7 -2 -3 -5 -7 -8 6 4 5 -2",
    "AABB 4 0 2 3 2 5 4 -2 -3 -6 -7",
    "AABB 6 0 7 7 -2 -3 5 -6 5 4 -2",
    "AABBAA 8 0 4 6 2 5 -8 -4 -5 8 -5 3 2 8 -5 11 10 8 -5",
    "AABBMA 6 -3 4 3 2 -5 -6 -5 -2 -6 -3 8 -6 -7 -9 -10",
    "AABC 6 0 7 7 4 3 6 2 -4 -5 -2",
    "AABMA 4 -3 4 3 -6 3 2 6 5 -2",
    "AABMA 6 -3 4 3 2 -5 -6 -2 -3 6",
    "AABMA 7 3 2 4 -7 -1 4 -1 7 4 -5",
    "AABMAA 6 0 2 3 -6 6 -3 6 -3 9 8 6 5 2 1",
    "AABMAM 6 -3 4 3 2 -5 -6 5 -2 -3 8 6",
    "AABMBM 6 0 10 -1 -3 7 -4 2 7 -4 -5 -9 -6 6 -3",
    "AABMC 5 0 2 -6 3 -4 7 -4 2 -5 2 1 -6",
    "AABMCC 5 0 10 -2 -3 -5 9 -7 -8 6 4 1 4 9 8 7 -10 6",
    "AABMCC 8 0 7 2 -5 -6 -10 -7 -11 -8 -4 7 -5 2 -5 -6 -8 11 2",
    "AAMA 3 3 5 -2 4 -3 1 -3",
    "AAMAAAB 5 3 2 2 -5 -7 -4 -8 -9 6 -5 2 -5 2 11 10 -8 -5 -9",
    "AAMAAAMA 6 0 3 -10 -7 4 -6 9 -6 5 3 -1 -2 -7 -4 -8 -5 -10 -7",
    "AAMAAAMB 9 -3 7 11 -7 10 9 8 4 7 -5 7 6 3 -1 -2 -4 -5 10 -7",
    "AAMAAAMMA 6 0 15 11 8 7 5 4 -1 4 -6 3 -9 -10 -6 2 -7 5 -7 -8 11",
    "AAMAAB 6 0 2 -7 4 -5 6 9 6 3 -1 -2 -4 -5 -7",
    "AAMAABB 9 0 6 8 7 -10 1 4 7 -4 -1 6 -4 9 7 -4 12 10 7 6 3",
    "AAMAAM 4 0 2 3 2 6 4 -2 -3 -5 -7",
    "AAMAAMAA 6 0 3 -10 -7 4 -6 9 8 -5 8 6 3 -1 -2 -4 -5 -10 -7",
    "AAMAAMAMA 6 0 13 -5 -7 -8 -10 -12 9 6 -2 -3 5 -8 5 4 9 8 -5 -2 12",
    "AAMAAMB 4 0 5 -9 -5 -6 3 2 8 -6 -7 4 -2 -3 -9",
    "AAMAAMMAA 6 0 4 -9 2 -5 -6 -7 -4 9 -7 -8 -5 2 -5 2 12 11 -8 -5 -9",
    "AAMAB 3 3 7 -3 -5 -7 4 1 -3 1 7",
    "AAMAB 7 3 8 4 7 2 1 -3 5 -6 5",
    "AAMABB 9 -3 5 6 2 5 -8 -9 -2 5 -3 8 5 4",
    "AAMABMA 6 0 3 2 -5 -6 -5 -2 8 -5 8 -5 3 -6 3 -9 -10",
    "AAMAMA 4 0 4 -5 -6 3 2 6 4 -2 -3",
    "AAMAMAA 3 3 0 -7 9 -7 6 -8 5 3 -1 -2 -4",
    "AAMAMAA 6 3 0 -4 -1 -5 -6 4 -1 -7 -4 9 -7 -8 5 3",
    "AAMAMAAMAM 6 0 4 3 2 -5 -6 -8 -5 -2 11 10 -7 10 -12 9 6 -3 -5 -7 -8 -13 -10",
    "AAMAMAAMMA 7 0 9 -1 3 -12 2 -5 9 -7 -8 6 -7 -8 11 10 9 6 5 4 3 -7 -8 -12",
    "AAMAMAMA 6 3 0 -5 -2 -6 -7 4 -2 9 -7 -4 1 -4 -8 -5 -10 -7",
    "AAMAMAMAAM 7 0 14 13 11 9 -7 -8 5 3 -10 -12 2 -7 -9 6 5 9 8 -5 -6 -2 -3 -7",
    "AAMAMB 3 3 0 8 -6 8 7 5 3 -1 -2 -4",
    "AAMAMB 5 3 1 3 -5 -2 7 -4 7 6 -8 5 3 1",
    "AAMAMB 8 3 1 6 -1 4 -1 -3 5 8 6 4",
    "AAMAMBA 6 0 4 3 2 -5 -6 6 9 6 4 -2 -3 -5 -7 -8 -10",
    "AAMAMBMA 9 0 1 7 5 4 -1 -6 4 -1 -7 4 3 9 -7 -8 -10 -11",
    "AAMAMBMB 9 -3 9 11 4 -7 -8 11 2 5 -8 -9 6 5 -2 -8 5 4 10 -7",
    "AAMAMMA 5 0 6 -7 -8 5 3 2 -4 6 5 -2 -3",
    "AAMB 3 0 4 -1 -3 -4 2 -3",
    "AAMBA 4 3 1 2 -4 -6 3 2 7 -5 -6 3",
    "AAMBA 7 3 8 4 7 1 -4 5 1 4 -6",
    "AAMBAMA 9 0 5 6 2 5 -8 -9 -2 -4 6 5 3 9 -6",
    "AAMBB 6 0 3 -6 -7 4 5 4 -1 4 -6 -1 4",
    "AAMBBA 9 3 10 7 10 6 9 4 7 2 -5 6 -8 -2 5 4",
    "AAMBBAM 8 3 17 -3 -4 1 8 7 -4 1 -6 -3 -10 7 -5 -6 -10 -7 -11 -8",
    "AAMBBMA 11 3 11 8 11 -1 2 5 -7 9 2 5 8 -10 3",
    "AAMBBMAMA 6 0 9 10 9 8 -4 -5 8 2 -5 -6 -9 -10 -11 8 -5 -2 13 -11 8 7 -4 -12 -14",
    "AAMBMA 5 3 1 3 -4 -5 -2 -6 3 8 -6 3 1 -7",
    "AAMBMA 8 3 2 7 6 -1 4 -1 -3 7 5 4",
    "AAMBMAA 7 0 8 -6 9 -7 4 -7 -8 2 5 6 5 -2 5 4 9",
    "AAMMA 3 3 1 -3 5 -2 5 -2 1",
    "AAMMAA 3 0 5 -4 1 -7 -4 1 7 -4",
    "AAMMAA 4 0 1 -4 -4 -1 7 -4 -1 7 -4",
    "AAMMAAMA 4 3 1 2 -7 -4 -8 -5 3 10 -8 -9 7 -4 2 -5",
    "AAMMAAMB 9 0 4 -9 -10 4 7 5 4 -1 8 7 4 -1 4 -9 7 6",
    "AAMMAAMMAA 7 0 9 8 -4 7 -10 1 -4 7 6 5 -7 -4 -1 9 -7 -4 -8 -11 13 12 10 9",
    "AAMMAB 6 3 2 1 4 4 3 -1 7 6 -3 5 4 -8",
    "AAMMAB 8 3 9 4 2 -5 8 1 4 7 5 -6",
    "AAMMABMA 5 0 13 7 6 -9 -10 -3 -4 7 1 -4 6 1 -4 -5 -7 10",
    "AAMMAMA 5 0 8 -4 7 -4 2 -5 -6 1 4 -4 7",
    "AAMMAMB 9 -3 3 8 4 7 -1 4 7 -1 4",
    "AAMMB 3 0 2 -4 1 -4 -1 6 -4",
    "AAMMB 6 0 1 4 -1 3 -1 6 4",
    "AAMMBA 5 3 1 -5 -4 -5 3 -1 8 -5 8 -5 3 2",
    "AAMMMA 3 3 3 1 -4 1 6 -3 6 -3",
    "AAMMMAA 5 0 2 2 -5 -4 -5 8 -5 3 2 8 -5",
    "AAMMMB 4 0 2 -5 2 -4 -5 7 -5 3 2",
    "AAMMMB 6 0 4 -3 6 5 4 -2 5 -2 1",
    "AAMMMMAA 6 0 6 8 7 -5 2 -5 -6 -4 -5 8 -5 3 2",
    "AAMMMMB 6 0 3 2 -5 -6 -3 -4 7 -4 2 -5 8",
    "AAMMMMMA 3 3 1 -3 8 -5 -2 8 -5 -2 1 -6",
    "AAMMMMMAA 3 0 3 -7 -4 1 10 -7 -4 -1 10 -7 -4",
    "AB 2 3 1 -2 2 2",
    "AB 3 3 3 1 -2 1",
    "ABA 3 0 3 1 -4 1 4",
    "ABA 4 0 0 -1 4 -1 4",
    "ABAACMM 6 -3 11 -5 -7 -10 -11 8 2 1 -4 -6 -7 5 8 7 -4 -5",
    "ABACAM 9 -3 7 10 5 -8 2 5 -8 -9 -2 5 4 -6",
    "ABACB 6 -6 6 -5 2 -8 -5 -9 -6 -5 8 -2 -5 -6 4",
    "ABACC 7 -6 4 5 2 -8 5 6 9 5 8 -2 5 4 -6",
    "ABB 2 3 3 -2 -3 1 5 -3",
    "ABB 6 3 4 -2 5 3 -4 2",
    "ABBA 6 0 4 -2 4 3 -6 -2 -4 6 -3",
    "ABBMA 6 0 7 4 -1 3 -6 -7 2 5 -3 -4 7",
    "ABBMA 8 0 4 -8 2 5 -8 3 2 6 -3",
    "ABBMAB 11 0 3 -8 10 9 3 -1 6 3 2 9 6 -3",
    "ABBMAC 5 0 7 -2 -8 -9 6 -3 -4 -5 9 8 7 -10 6 4 -2 -3",
    "ABBMB 6 -3 4 -8 5 1 4 -4 -1 6 -4 -5 -7 -8",
    "ABBMC 9 3 10 -5 2 1 -4 7 6 -8 -9 5 8",
    "ABBMCA 8 0 4 -11 4 -7 -8 -4 -5 8 -6 3 -1 -6 3 2 -7 11 -8",
    "ABBMCC 6 -3 12 4 -7 -10 -12 4 -7 -9 1 4 -6 1 4 -7 -4 10 -7 -8",
    "ABBMMB 9 -3 7 -5 2 -5 -6 9 8 7 -2 5 4 8",
    "ABBMMMA 10 0 2 9 8 3 -1 6 3 2 9 6 -3",
    "ABC 3 3 4 -5 -2 4 -3 -3 2",
    "ABC 5 3 6 1 1 -4 -5 3 -5",
    "ABMA 3 0 3 1 -4 1 -4 -4",
    "ABMAAAAM 9 -3 10 8 1 -4 7 -10 -12 -5 7 6 -9 -4 -1 7 -4 -5 10 8",
    "ABMAAC 6 -3 4 1 -8 5 4 7 6 5 -8 -9 4 7 -1 4",
    "ABMAAC 7 -3 2 -8 5 6 9 5 8 4 7 -1 4 7 -1 4",
    "ABMAAM 5 3 2 4 3 -4 7 6 -3 6 4 2 1 -8",
    "ABMAAMA 9 0 8 9 8 -10 5 8 1 4 7 4 -1 7 4",
    "ABMAB 3 0 3 1 -4 1 7 6 -4 -5 -8",
    "ABMAB 8 0 4 -2 3 7 6 3 6 2 5",
    "ABMAC 3 0 3 -6 -2 -3 -6 -7 5 -2 -3",
    "ABMAC 8 0 6 1 8 5 4 -6 -7 -1 4",
    "ABMAMA 3 3 0 -6 8 -6 4 -2 -3 1 -7 -4",
    "ABMAMA 9 3 1 7 -1 3 -4 2 7 5",
    "ABMAMAMA 8 0 7 -11 1 -4 -5 8 7 6 -4 -1 7 -4 -5 -8 11 9 7",
    "ABMAMAMC 9 -3 8 -8 10 9 5 8 1 4 7 -4 -1 -5 -6 -7 4 -8 11 10",
    "ABMAMMA 6 -3 4 -8 5 1 4 -4 -1 -5 -6 -7 4 -8",
    "ABMB 6 -3 3 5 1 4 -1 4",
    "ABMC 3 -3 3 1 -4 1 -4 -5",
    "ABMC 6 3 5 1 4 -6 1 4 -3 4",
    "ABMCA 5 0 7 1 -4 1 -6 -3 -8 -5 -4 -5 8",
    "ABMMA 3 0 1 1 -4 -1 6 -4 -5",
    "ABMMA 6 0 6 5 1 4 -6 1 4",
    "ABMMAB 6 0 10 -4 -6 8 5 2 1 -4 -6 -7 5 -4 7",
    "ABMMB 6 3 1 -6 3 -1 6 4 -1 -5 4 3",
    "ABMMB 9 3 4 -2 3 6 -7",
    "ABMMMA 6 0 3 5 1 4 4 -1 4 7 6",
    "ABMMMA 7 0 1 5 -1 4 -1 4 7 6",
    "AMAAAAB 8 -3 7 2 -5 -7 -9 -10 8 6 6 9 -3 -4 7 -5 2 -5",
    "AMAAAAMA 6 0 6 7 -2 -3 6 5 4 7 -5 -2 10 8 7 -4 -9 7 -11",
    "AMAAAB 6 0 4 -7 -8 5 4 -5 -2 7 6 -3 1 6 -3",
    "AMAAAMAMA 6 0 13 -5 -7 -8 -10 -12 9 6 -2 -3 6 -8 5 4 9 8 -5 -2 12",
    "AMAAAMM 5 0 2 2 -5 -4 -5 2 8 7 -5 2 -5",
    "AMAAB 4 3 1 2 -4 -5 2 7 6 -5 2 -5",
    "AMAAB 6 3 0 3 -1 6 4 -1 4 -5 3 -7",
    "AMAABMA 9 0 2 6 -9 -3 5 4 2 1 -6 9 8 5 4",
    "AMAABMM 9 3 1 7 3 -1 6 3 2 -4 9 7 -8",
    "AMAAMAAMAM 7 0 8 5 3 -8 -12 -9 6 2 5 9 8 -10 -5 13 -2 -6 -7 12 5 10 -7 -8",
    "AMAAMAAMB 6 -3 13 12 -8 -9 11 -5 -6 -9 -10 8 3 2 -5 -6 -8 -5 -2 11 -8 -5",
    "AMAAMAB 9 0 3 5 -8 -9 -2 5 -2 4 -7 4 1 -7 -8",
    "AMAAMAM 5 0 6 6 -4 -5 -8 2 -5 6 -3 -4 2",
    "AMAAMAMA 4 3 0 -7 -8 5 -3 10 -8 -9 6 -3 2 -4 1 -5",
    "AMAAMAMA 6 3 0 -5 -2 8 -5 -2 8 -9 7 -4 1 6 -4 -5 -10 -7",
    "AMAAMAMB 9 0 2 -10 7 -3 -4 -1 -5 -6 3 2 -7 -4 9 -7 -8 -10",
    "AMAAMB 5 3 2 2 -5 -4 -5 2 7 6 -5 2 -5 -8",
    "AMAAMB 9 3 4 7 -8 4 7 -1 3 2",
    "AMAAMBAM 5 0 11 7 -10 4 7 -2 -3 6 5 1 4 3 -7 -8 11 10",
    "AMAAMBMA 9 0 1 7 -3 -4 -1 -5 -6 3 2 -7 -4 9 -7 -8 -10 -11",
    "AMAAMMA 2 0 5 -7 4 -2 -3 1 -7",
    "AMAAMMA 5 0 8 7 -2 -3 6 5 1 4 3 -4 7",
    "AMAAMMMA 6 0 4 -8 5 1 4 -4 -1 7 6 -3 -8 6 5",
    "AMAB 2 0 4 4 -2 -3 1",
    "AMAB 6 0 1 4 -1 3 2",
    "AMABB 6 0 7 7 1 -4 6 5 1 4 -3 6 5",
    "AMABBM 9 0 7 8 4 7 2 5 -6 -9 3 2",
    "AMAMA 3 3 0 -3 5 -3 1 -4 1",
    "AMAMAAB 7 0 2 -8 5 -4 -1 -5 7 10 7 4 -1 -3 -5 -6 -8",
    "AMAMAB 9 3 6 4 2 -5 8 6 -7 2",
    "AMAMABMA 9 0 6 7 6 -9 -10 4 7 -3 -4 -1 -5 -6 3 2 -7 10",
    "AMAMAM 3 3 0 6 -3 5 -3 1 -4 1",
    "AMAMAMA 5 0 6 5 -2 5 -7 4 3 6 5 -2 -7",
    "AMAMAMAM 6 0 8 9 8 7 5 3 2 -4 -6 6 5 -2 5",
    "AMAMAMAMAMAM 9 0 15 -4 8 7 1 -4 -5 -10 -13 7 -10 -15 7 -12 6 -9 -7 10 -4 9 13 -1 12 -6 -3 9 8 -10",
    "AMAMAMB 6 3 1 4 -5 -2 6 9 6 -3 -4 1 7 -4 -6 -8",
    "AMAMBB 6 0 5 1 -7 -8 5 4 -4 7 6 -1 -3 6 5",
    "AMAMBB 9 0 6 -9 6 2 5 -8 -9 3 2 -4",
    "AMAMBM 4 0 5 -1 -2 -4 -5 3 -4 7 -4",
    "AMAMBM 6 0 6 7 5 3 2 -4 -6 -2 5",
    "AMAMBM 7 0 4 2 -5 -5 -7 3 2 -4",
    "AMAMM 3 0 4 -1 -3 -4 2",
    "AMAMMA 3 3 0 6 -3 6 -3 1 -4 1",
    "AMB 3 3 0 3 -1 3 2",
    "AMBAAAMB 12 0 12 2 -5 -6 -8 11 -13 -8 11 10 -13 7 10 -2 -3 6 5",
    "AMBAMB 6 0 3 2 -5 -6 5 4 -2 -3 -6 -7 -8 5 -9",
    "AMBAMB 9 0 3 8 4 7 -2 4 3 1 7 -4",
    "AMBAMC 6 0 5 -3 4 1 -7 4 6 5 4 -7 -8 -1 4",
    "AMBAMM 6 0 8 -1 -2 -4 7 -4 3 -5 -6",
    "AMBB 6 3 3 2 -3 -6 3 2 6 5",
    "AMBBAAM 8 -3 2 -9 6 -4 -1 -5 8 7 4 -1 -3 -5 -6 11 -8 -9",
    "AMBBAM 6 0 3 2 -5 -6 6 4 -2 -3 9 7 6 -8 5",
    "AMBBAMC 9 0 4 -9 -10 4 7 -4 -1 -5 8 7 4 -1 -3 -5 11 10 8 7 -4",
    "AMBBM 9 3 4 2 -3 -6 7",
    "AMBBMAB 9 0 7 11 10 9 5 8 4 7 -5 -2 7 6 -3 -4 1 10 9 7 -4",
    "AMBBMAC 9 0 8 -11 -12 9 2 -5 -5 8 7 6 4 -2 -3 -5 9 -6 12 9 8",
    "AMBBMAM 4 0 1 2 9 8 -5 -2 8 -10 7 6 -3 6 5",
    "AMBBMAM 7 0 2 2 5 -4 -5 -6 3 2 -8 10 7 -4 -6 -8 -9",
    "AMBBMB 9 -3 8 -6 3 2 -5 -6 9 8 7 -2 5 8",
    "AMBBMC 4 -3 6 -8 -1 -2 -4 -5 3 9 -6 -7 5 -8",
    "AMBC 3 3 1 1 -4 -1 5 -4 -6 3",
    "AMBMA 6 0 3 -6 3 -6 -1 4 -1",
    "AMBMAB 6 0 8 -9 6 -2 -3 6 -8 5 4 6 5 -2 9",
    "AMBMAC 6 0 5 -8 -9 2 -5 -6 6 4 -2 -3 -5 9 -6",
    "AMBMB 6 -3 5 6 -2 -2 5 4 -2 5",
    "AMBMB 7 3 1 5 3 -1 6 3 2 -4 7",
    "AMBMB 9 3 4 2 -3 6 -7",
    "AMBMBMA 7 -6 6 6 -9 3 6 2 5 6 5 -2 9 8 5",
    "AMBMC 4 -3 5 -1 -2 -4 -5 3 6 5",
    "AMBMMC 8 -3 1 6 -2 4 3 1 7 6",
    "AMBMMMA 6 0 1 -6 5 -2 5 -2 8 7 5 4 1",
    "AMMAAB 8 -3 4 2 -5 7 6 3 2 6",
    "AMMAAMAB 9 0 5 6 2 5 -8 -9 -3 -4 -5 2 -6 8 -7 11 9 8",
    "AMMAAMB 6 3 1 4 -4 -5 -2 -6 -8 9 7 4 3 1 -6 -8",
    "AMMAB 3 0 5 -1 5 -3 -4 2 -4",
    "AMMAB 6 0 3 5 1 4 -1 4 3",
    "AMMAMB 6 0 7 6 -7 -2 -3 6 5 4 -2",
    "AMMAMMAM 5 3 1 3 -4 -1 7 -4 -1 6 -4 -5 -8 -5",
    "AMMB 3 -3 2 -2 -3 -2",
    "AMMBB 7 3 1 5 3 6 -1 3 2 -5 7",
    "AMMBM 6 3 5 1 -4 5 1 4",
    "AMMMAB 4 0 2 -5 2 -4 -5 3 7 -5 2",
    "AMMMAB 6 0 2 -5 -6 -2 5 4 -1 4 2",
    "AMMMABB 7 0 3 6 2 5 -4 -5 -6 3 2 8 7 -5 -6 -9 -10",
    "AMMMAMB 5 0 3 -7 4 3 -4 -1 6 -4 -1 -5 -7",
    "AMMMB 2 3 2 -5 -2 5 5 -2",
    "AMMMB 6 3 4 -5 2 -5 -5 2",
    "AMMMMA 3 0 2 -2 -3 5 -2 5",
    "AMMMMB 3 3 0 -5 -2 6 5 -3 -4 1",
    "AMMMMB 6 3 0 -1 4 -1 4 3 -5 -6",
    "AMMMMMB 6 -3 3 2 -5 -6 -2 -3 -4 -5",
    "AMMMMMMA 3 0 2 -2 -3 -5 -2 7 -5 -6",
    "BAAAAM 6 0 2 3 -6 -4 -5 -7 9 6 3 2 -5 -7 -8",
    "BAAAAM 9 6 0 -1 4 3 -1 -5 3 8 -6 7 -9 7",
    "BAAAM 4 3 0 6 5 -2 5 -7 4 -2 4 1",
    "BAAAM 6 3 0 -2 5 3 -6 3 -1 2 -5 -7",
    "BAAAMB 6 -3 9 -5 2 9 8 -5 2 8 -5 -6 -5 8 -2 -5",
    "BAAAMC 7 -3 8 9 7 -3 -4 6 -8 6 5 6 5 -2 -3 9",
    "BAAAMM 6 -3 6 -3 -5 -7 -8 6 4 5 -2 -3",
    "BAAB 7 0 2 6 5 -1 -2 5 4 -1",
    "BAAC 4 0 3 -7 -3 -4 6 -3 -4 2 7",
    "BAAMABM 9 -3 10 -3 -5 -6 9 -6 8 -11 8 4 7 5 -2 -3 8",
    "BAAMAC 6 -3 6 8 -5 7 -5 3 -6 -5 -2 -6 -3 9 8 -5",
    "BAAMAC 7 -3 6 -3 6 -3 6 -8 5 6 5 -2 -3 9 8 6",
    "BAAMAMB 9 -3 7 10 4 3 -6 9 8 7 -3 -4 -5 2 -6 9 -6",
    "BAAMB 8 0 6 7 -8 4 7 3 6 3 2",
    "BAAMCC 5 0 6 -8 -9 6 5 4 3 -7 -8 6 -3 -4 2 -9 -6 -10",
    "BAB 5 -3 2 4 3 3 2",
    "BAC 3 -3 1 -3 -3 -4 2",
    "BAMAAAM 7 0 4 4 3 -6 -7 -4 -5 -6 3 2 9 -6 8 -10 8",
    "BAMAABB 9 -3 6 -8 -9 -12 3 6 -9 -5 -2 -6 -3 -7 -8 -5 -9 6 12 -9 6 4 12",
    "BAMAAMB 8 -3 7 10 -6 9 8 7 3 6 6 5 -2 4 9 -6 4 3",
    "BAMAAMC 5 -3 4 -9 -5 -6 3 9 -6 -7 5 -2 -3 -8 -5 -10 -7",
    "BAMAAMC 9 -3 3 3 6 -9 -3 -4 -5 2 8 7 -4 -9 7 6 -10",
    "BAMAC 5 0 2 4 3 4 -3 -5 -6 -7 4 2 -8",
    "BAMAMAC 5 -3 5 -8 -9 -5 -6 3 -7 -8 -9 6 4 -2 -3 -5 -10",
    "BAMAMB 6 0 3 4 3 -6 -4 -5 -6 3 2 9 -6 9 8",
    "BAMAMC 6 0 3 4 3 -6 4 -3 -5 -6 -7 4 2 -8 -9",
    "BAMB 3 3 1 1 -5 6 4 -1 -3 -5",
    "BAMB 6 3 6 6 1 -2 5 3 -4 3",
    "BAMBMB 10 -3 3 9 5 8 -1 -2 5 4 -1 8",
    "BAMC 3 3 6 -2 -4 -6 3 1 -2 -4",
    "BAMC 6 3 2 -5 -6 3 -2 6 3 1",
    "BAMMMC 8 -3 2 3 6 3 2 -4 7 6",
    "BB 3 0 1 -3 3 2",
    "BBAAAM 9 -3 7 10 7 6 -8 3 6 -9 -2 -3 6 5",
    "BBAMB 9 3 2 8 7 -1 4 2 -1 7 5 3 -4",
    "BBC 3 0 4 2 1 -4 1 -5 -5",
    "BBM 6 0 2 -3 4",
    "BBMAMB 6 -3 8 9 -6 3 2 9 -6 -7 5 -5 8 -2 -5 -6",
    "BBMB 7 0 2 6 5 -1 -2 5 3 -1",
    "BBMC 3 0 3 -5 2 1 -5 -6 3 -1",
    "BBMC 6 0 4 -7 4 3 -6 4 3 -5 2",
    "BBMCCAM 6 -3 11 2 -8 -5 2 -11 -8 -5 -13 10 -9 -6 -8 11 -5 -8 -9 -2 -5 -6",
    "BBMCCAM 10 -3 14 -9 6 3 1 -9 6 4 -12 -9 7 -12 -9 -13 -10 6 9 -3 6 5",
    "BBMCMBM 9 0 11 7 -10 -10 -12 -5 -6 3 -6 9 8 7 6 -3 -4 2 -5 9 8",
    "BBMM 2 0 0 -4 -5 3 2",
    "BCB 6 0 4 6 5 3 -4 2 2",
    "BMAAAM 5 -3 2 -6 3 -4 -5 3 8 -5 2 -6",
    "BMAACAM 9 -3 8 11 10 7 6 3 -8 6 -9 5 4 3 -6 -7 2",
    "BMAAM 3 0 1 -3 6 4 -2 -3 -5",
    "BMAAMC 6 0 7 -9 6 -3 6 -8 5 4 6 5 -2 -3 -7",
    "BMAAMM 6 0 7 -2 -4 7 -4 3 -5 -6 -2",
    "BMACCMB 6 -3 11 -8 -11 -12 -2 -4 -5 -8 -9 3 -5 -6 -8 -5 -2 -9 -6 -10 -11 9",
    "BMAMAM 4 0 2 -3 -4 6 4 -2 -3 -5 -7",
    "BMAMAM 6 0 3 4 3 -6 -2 -3 -5 7 6",
    "BMAMB 4 3 6 2 1 -4 -7 1 -4 -4 7 6",
    "BMAMC 4 -3 4 -2 -4 -5 3 6 5 -2",
    "BMAMM 6 3 2 5 4 -2 3 1",
    "BMB 3 0 1 -3 3 -2 -2",
    "BMB 6 0 2 3 -4",
    "BMBAM 6 -3 2 3 -6 4 7 3 6 2",
    "BMBMC 6 -6 2 3 -6 5 4 3 -6 -7 2",
    "BMCMB 5 -6 4 -6 -7 4 3 6 5 -2 -3",
    "BMM 2 0 0 -2 -2",
    "BMMB 2 0 0 5 4 -2 -3",
    "BMMB 6 0 2 3 -5 2 5",
    "BMMC 3 0 4 -3 1 -5 -2 -3",
    "BMMMB 6 0 4 6 5 3 -4 3 2",
    "BMMMC 3 0 4 2 1 -4 1 -4 -5",
    "M 0 0 0",
    "MAAABBM 9 -3 4 6 5 -8 -9 5 -2 8 5 -3 11 8 5 4 1",
    "MAAMBBM 9 0 10 9 5 8 3 6 -7 -10 2 5 8 4 -1",
    "MABMAM 6 0 6 -6 3 -6 -7 2 5 4 -1",
    "MAMAMAM 3 3 0 7 -4 6 -5 2 -5 2 1",
    "MAMBAMABM 7 -3 8 -7 -10 -11 9 4 3 -6 -7 -7 -4 -1 10 9 -6 -3 8 -6 -7 13 -10",
    "MBMAAMBM 8 0 10 -4 7 6 -9 -11 1 -4 6 5 -8 5 -3 -4 -6 9 8",
    "MBMAMBM 6 -3 8 7 -4 7 -9 6 5 1 4 6 -3 -4",
    "MM 0 0 0",
    "MMM 0 0 0"
)

NEUTRAL_LIFT_SEEDS: Tuple[str, ...] = (
    "BC 3 0 1 -1 -2 -3",
    "BBB 6 0 3 -6 3 -6 -2 -2 5",
    "BBCC 6 0 6 -8 5 5 3 -9 -6 6 9 -3 -4 2 -5",
    "BCBC 6 0 3 -3 6 4 4 -3 7 -4 2 -5 -6 -8 -9",
    "AAAAAA 6 0 3 2 -5 -6 6 -3 6 -4 9 8 6 5 2",
    "AAAAABAC 9 0 9 -3 4 -7 4 -13 10 9 8 7 9 8 7 6 5 12 11 10 9 8 4 -1 7 4 -1 -13 -14 12",
)


def dihedral_4_charts(
    w: str, e: int, pr: int, front: Sequence[int], back: Sequence[int]
) -> List[Tuple[str, int, int, int, Chart191]]:
    n = word_w(w)

    def mir(seq: Sequence[int]) -> List[int]:
        return [(-1 if m > 0 else 1) * (n - abs(m) - 2) for m in seq]

    inv_w = w.translate(str.maketrans("BC", "CB"))
    rev_inv = inv_w[::-1]
    rev_w = w[::-1]
    ub = invert_word(back)
    uf = invert_word(front)

    def mk(s: str, ee: int, f: List[int], b: List[int]) -> Tuple[str, int, int, int, Chart191]:
        q = word_q(s)
        return (s, ee, ee - q, pr, (perm_word(s), ee, f, b))

    return [
        mk(w, e, list(front), list(back)),
        mk(rev_inv, n - e, mir(front), mir(back)),
        mk(inv_w, n - e, ub, uf),
        mk(rev_w, e, mir(ub), mir(uf)),
    ]


class VerifiedBank:
    def __init__(self) -> None:
        assert len(AGY25_SEEDS_376) == 376
        self.guarded: Dict[Tuple[str, int], Tuple[int, int, Chart191]] = {}
        self.unmarked_lift: Dict[Tuple[str, int], Chart191] = {}

        for raw in AGY25_SEEDS_376:
            toks = raw.split()
            w = toks[0]
            e, pr, fsz = int(toks[1]), int(toks[2]), int(toks[3])
            mvs = [int(x) for x in toks[4:]]
            assert 0 <= fsz <= len(mvs)
            n = word_w(w)
            assert e % 3 == 0 or (n - e) % 3 == 0
            for sw, se, sde, spr, sch in dihedral_4_charts(w, e, pr, mvs[:fsz], mvs[fsz:]):
                assert verify_chart_191(sch, boundaries(sw)) == spr
                k = (sw, se)
                if k not in self.guarded or spr < self.guarded[k][1]:
                    self.guarded[k] = (sde, spr, sch)

        self.nxt: List[List[int]] = [[-1, -1, -1, -1]]
        self.specs: List[List[Tuple[int, int, int, str, int]]] = [[]]
        for (w, e), (de, pr, _) in sorted(self.guarded.items()):
            u = 0
            for c in w:
                cid = ch_id(c)
                v = self.nxt[u][cid]
                if v == -1:
                    v = len(self.nxt)
                    self.nxt[u][cid] = v
                    self.nxt.append([-1, -1, -1, -1])
                    self.specs.append([])
                u = v
            if -9 <= de <= 12 and pr <= 21:
                self.specs[u].append((de, max(-15, pr), 1 if e >= 3 else 0, w, e))

        self.has_out = [any(c != -1 for c in row) for row in self.nxt]

        for raw in NEUTRAL_LIFT_SEEDS:
            toks = raw.split()
            w = toks[0]
            e, pr, fsz = int(toks[1]), int(toks[2]), int(toks[3])
            mvs = [int(x) for x in toks[4:]]
            for sw, se, _, spr, sch in dihedral_4_charts(w, e, pr, mvs[:fsz], mvs[fsz:]):
                assert verify_chart_191(sch) == spr
                self.unmarked_lift[(sw, se)] = sch


def compute_menu(vb: VerifiedBank, s: str) -> List[List[int]]:
    n = len(s)
    dp = [[[INF, INF] for _ in range(MENU_ND)] for _ in range(n + 1)]
    dp[0][-MENU_MIN_D][0] = 0
    s_ids = [ch_id(c) for c in s]
    nxt = vb.nxt
    specs = vb.specs
    for i in range(n):
        u = 0
        dpi = dp[i]
        for j in range(i, n):
            u = nxt[u][s_ids[j]]
            if u == -1:
                break
            sp_list = specs[u]
            if not sp_list:
                continue
            dpj = dp[j + 1]
            for de, price, wide, _, _ in sp_list:
                lo = 0 if de >= 0 else -de
                hi = MENU_ND - de if de >= 0 else MENU_ND
                for k in range(lo, hi):
                    old0, old1 = dpi[k][0], dpi[k][1]
                    dst = dpj[k + de]
                    if old0 < INF:
                        nv = -15 if old0 + price < -15 else old0 + price
                        if nv <= 21 and nv < dst[wide]:
                            dst[wide] = nv
                    if old1 < INF:
                        nv = -15 if old1 + price < -15 else old1 + price
                        if nv <= 21 and nv < dst[1]:
                            dst[1] = nv
    return dp[n]


def solve_circle_bool(vb: VerifiedBank, s: str, cap: int) -> bool:
    for rot in range(len(s)):
        r = compute_menu(vb, s[rot:] + s[:rot])
        if r[3 - MENU_MIN_D][1] <= cap:
            return True
    return False


def reconstruct_circle_partition(
    vb: VerifiedBank, s: str, cap: int
) -> Tuple[int, List[Tuple[str, int, Chart191]]]:
    length = len(s)
    site_off = 0
    for rot in range(length):
        sr = s[rot:] + s[:rot]
        s_ids = [ch_id(c) for c in sr]
        dp = [[[INF, INF] for _ in range(MENU_ND)] for _ in range(length + 1)]
        pred: List[List[List[Optional[Tuple[int, int, int, str, int]]]]] = [
            [[None, None] for _ in range(MENU_ND)] for _ in range(length + 1)
        ]
        dp[0][-MENU_MIN_D][0] = 0
        for i in range(length):
            u = 0
            for j in range(i, length):
                u = vb.nxt[u][s_ids[j]]
                if u == -1:
                    break
                for de, price, wide, tw, te in vb.specs[u]:
                    lo = max(0, -de)
                    hi = min(MENU_ND, MENU_ND - de)
                    for k in range(lo, hi):
                        for wf in (0, 1):
                            old = dp[i][k][wf]
                            if old == INF:
                                continue
                            nv = max(-15, old + price)
                            nk = k + de
                            nwf = wf | wide
                            if nv <= 21 and nv < dp[j + 1][nk][nwf]:
                                dp[j + 1][nk][nwf] = nv
                                pred[j + 1][nk][nwf] = (i, k, wf, tw, te)
        if dp[length][3 - MENU_MIN_D][1] <= cap:
            tiles: List[Tuple[str, int, Chart191]] = []
            ci, ck, cw = length, 3 - MENU_MIN_D, 1
            while ci > 0:
                pr_item = pred[ci][ck][cw]
                assert pr_item is not None
                pi, pk, pw, tw, te = pr_item
                tiles.append((tw, te, vb.guarded[(tw, te)][2]))
                ci, ck, cw = pi, pk, pw
            tiles.reverse()
            return site_off, tiles
        site_off += letter_w(s[rot])
    raise AssertionError(f"failed to reconstruct {s}")


# ============================================================================
# Suite 1: Unconditional Equation (1108) & Cut-Protection Positional Obstructions
# ============================================================================

def inv_count(r: Sequence[int]) -> int:
    c = 0
    n = len(r)
    for i in range(n):
        ri = r[i]
        for j in range(i + 1, n):
            if ri > r[j]:
                c += 1
    return c


def inv_dist(cur: Sequence[int], inv_tgt: Sequence[int]) -> int:
    c = 0
    n = len(cur)
    for i in range(n):
        ti = inv_tgt[cur[i]]
        for j in range(i + 1, n):
            if ti > inv_tgt[cur[j]]:
                c += 1
    return c


def sortable_1108(row: Tuple[int, ...], bud: int, memo: Dict[Tuple[Tuple[int, ...], int], bool]) -> bool:
    if all(row[i - 1] <= row[i] for i in range(1, len(row))):
        return True
    if len(row) < 4:
        return False
    key = (row, bud)
    if key in memo:
        return memo[key]
    n = len(row)
    for st in range(n - 3):
        a, b, c, d = row[st], row[st + 1], row[st + 2], row[st + 3]
        cp = 2 * ((b > a) + (c > a) + (d > a))
        if cp <= bud:
            nr = row[:st] + (b, c, d, a) + row[st + 4:]
            if sortable_1108(nr, bud - cp, memo):
                memo[key] = True
                return True
        cn = 2 * ((a < d) + (b < d) + (c < d))
        if cn <= bud:
            nr = row[:st] + (d, a, b, c) + row[st + 4:]
            if sortable_1108(nr, bud - cn, memo):
                memo[key] = True
                return True
    memo[key] = False
    return False


def exact_guarded_single_tile_exists(w: str, e: int, max_pr: int) -> bool:
    n = word_w(w)
    if e < 0 or e > n or (e % 3 != 0 and (n - e) % 3 != 0):
        return False
    if e * (n - e) + max_pr < 0:
        return False
    max_mvs = (e * (n - e) + max_pr) // 3
    sig = perm_word(w)
    inv_sig = [0] * n
    for i, v in enumerate(sig):
        inv_sig[v] = i
    cuts = boundaries(w)
    slots = n - 3
    if slots <= 0:
        return all(sig[(i + e) % n] == i for i in range(n)) and -e * (n - e) <= max_pr

    id_p = list(range(n))
    found = False

    def search_front_to_p(tgt_p: List[int], max_rem: int, lc: List[int], rc: List[int]) -> None:
        nonlocal found
        inv_p = [0] * n
        for i, v in enumerate(tgt_p):
            inv_p[v] = i
        if inv_dist(id_p, inv_p) > 3 * max_rem:
            return

        def dfs(rem: int, cp: List[int], la: List[int], ra: List[int]) -> None:
            nonlocal found
            if found:
                return
            if cp == tgt_p:
                if all(ra[k] <= e + lc[k] and la[k] >= e - n + rc[k] for k in range(len(cuts))):
                    found = True
                    return
            if rem == 0:
                return
            for s in range(1, slots + 1):
                for sgn in (1, -1):
                    mv = sgn * s
                    np = list(cp)
                    rot_linear_inplace(np, mv)
                    if inv_dist(np, inv_p) > 3 * (rem - 1):
                        continue
                    nla = [step_cut(n, la[k], -1, mv) for k in range(len(cuts))]
                    nra = [step_cut(n, ra[k], 1, mv) for k in range(len(cuts))]
                    dfs(rem - 1, np, nla, nra)
                    if found:
                        return

        dfs(max_rem, list(id_p), list(cuts), list(cuts))

    def search_back_to_y(tgt_y: List[int], max_rem: int, la: List[int], ra: List[int]) -> None:
        nonlocal found
        inv_y = [0] * n
        for i, v in enumerate(tgt_y):
            inv_y[v] = i
        if inv_dist(id_p, inv_y) > 3 * max_rem:
            return

        def dfs(rem: int, cq: List[int], lc: List[int], rc: List[int]) -> None:
            nonlocal found
            if found:
                return
            if cq == tgt_y:
                if all(ra[k] <= e + lc[k] and la[k] >= e - n + rc[k] for k in range(len(cuts))):
                    found = True
                    return
            if rem == 0:
                return
            for s in range(1, slots + 1):
                for sgn in (1, -1):
                    m_inv = -(sgn * s)
                    nq = list(cq)
                    rot_linear_inplace(nq, m_inv)
                    if inv_dist(nq, inv_y) > 3 * (rem - 1):
                        continue
                    nlc = [step_cut(n, lc[k], -1, m_inv) for k in range(len(cuts))]
                    nrc = [step_cut(n, rc[k], 1, m_inv) for k in range(len(cuts))]
                    dfs(rem - 1, nq, nlc, nrc)
                    if found:
                        return

        dfs(max_rem, list(id_p), list(cuts), list(cuts))

    half = max_mvs // 2

    def enum_u(used: int, cp: List[int], la: List[int], ra: List[int]) -> None:
        if found:
            return
        y = [sig[cp[(i + e) % n]] for i in range(n)]
        search_back_to_y(y, max_mvs - used, la, ra)
        if found or used == half:
            return
        for s in range(1, slots + 1):
            for sgn in (1, -1):
                mv = sgn * s
                np = list(cp)
                rot_linear_inplace(np, mv)
                nla = [step_cut(n, la[k], -1, mv) for k in range(len(cuts))]
                nra = [step_cut(n, ra[k], 1, mv) for k in range(len(cuts))]
                enum_u(used + 1, np, nla, nra)
                if found:
                    return

    enum_u(0, list(id_p), list(cuts), list(cuts))

    if not found and max_mvs - half - 1 >= 0:
        bmax = max_mvs - half - 1

        def enum_v(used: int, cq: List[int], lc: List[int], rc: List[int]) -> None:
            if found:
                return
            tgt_p = [0] * n
            for i in range(n):
                tgt_p[(i + e) % n] = inv_sig[cq[i]]
            search_front_to_p(tgt_p, max_mvs - used, lc, rc)
            if found or used == bmax:
                return
            for s in range(1, slots + 1):
                for sgn in (1, -1):
                    m_inv = -(sgn * s)
                    nq = list(cq)
                    rot_linear_inplace(nq, m_inv)
                    nlc = [step_cut(n, lc[k], -1, m_inv) for k in range(len(cuts))]
                    nrc = [step_cut(n, rc[k], 1, m_inv) for k in range(len(cuts))]
                    enum_v(used + 1, nq, nlc, nrc)
                    if found:
                        return

        enum_v(0, list(id_p), list(cuts), list(cuts))

    return found


def verify_suite1_obstructions(vb: VerifiedBank) -> None:
    loc: Dict[str, List[Tuple[Tuple[int, ...], Tuple[int, ...], int]]] = {}
    cinv: Dict[str, int] = {}
    for ch in ("M", "A", "B", "C"):
        sig = perm_word(ch)
        cinv[ch] = inv_count(sig)
        entries: List[Tuple[Tuple[int, ...], Tuple[int, ...], int]] = []
        for ord_p in itertools.permutations(range(len(sig))):
            for e in range(len(ord_p) + 1):
                s = ord_p[:e]
                t = ord_p[e:]
                ts = t + s
                y = [sig[x] for x in ts]
                pr = inv_count(ord_p) + inv_count(y) - len(s) * len(t)
                entries.append((s, t, pr))
        loc[ch] = entries

    def prove_tile_lb_gt(u: str, req_e: int, max_v: int) -> bool:
        memo: Dict[Tuple[Tuple[int, ...], int], bool] = {}
        sig = perm_word(u)
        n = len(sig)
        sites = boundaries(u)
        suf = [0] * (len(u) + 1)
        for k in range(len(u) - 1, -1, -1):
            suf[k] = suf[k + 1] + cinv[u[k]]
        cs: List[int] = []
        ct: List[int] = []
        violated = False

        def dfs(k: int, bare: int) -> None:
            nonlocal violated
            if violated or len(cs) > req_e or len(ct) > n - req_e or bare - suf[k] > max_v:
                return
            if k == len(u):
                p = tuple(cs + ct)
                ts = ct + cs
                y = tuple(sig[x] for x in ts)
                for bud in range(0, max_v - bare + 1, 2):
                    for b1 in range(0, bud + 1, 2):
                        if sortable_1108(p, b1, memo) and sortable_1108(y, bud - b1, memo):
                            violated = True
                            return
                return
            b = sites[k]
            for ls, lt, lpr in loc[u[k]]:
                os, ot = len(cs), len(ct)
                for x in ls:
                    cs.append(b + x)
                for x in lt:
                    ct.append(b + x)
                dfs(k + 1, bare + lpr)
                del cs[os:]
                del ct[ot:]
                if violated:
                    return

        dfs(0, 0)
        return not violated

    sub_lb_cache: Dict[str, Dict[int, int]] = {}

    def get_sub_lb(u: str) -> Dict[int, int]:
        if u in sub_lb_cache:
            return sub_lb_cache[u]
        res: Dict[int, int] = {}
        n = word_w(u)
        na = u.count("A")
        if n < 4:
            sig = perm_word(u)
            for e in range(n + 1):
                if e % 3 != 0 and (n - e) % 3 != 0:
                    continue
                if all(sig[(i + e) % n] == i for i in range(n)):
                    res[e] = -e * (n - e)
            sub_lb_cache[u] = res
            return res
        if n == 4:
            sig = perm_word(u)
            if not all((sig[i] - sig[0]) % 4 == i for i in range(4)):
                sub_lb_cache[u] = res
                return res
        par = 3 * (na % 2)
        cands = [-6, 0] if par == 0 else [-9, -3, 3]
        for e in range(n + 1):
            if e % 3 != 0 and (n - e) % 3 != 0:
                continue
            lb = par + 6
            for cv in cands:
                if not prove_tile_lb_gt(u, e, cv):
                    lb = cv
                    break
            res[e] = lb
        iu = u.translate(str.maketrans("BC", "CB"))
        inv_res = {n - ee: vv for ee, vv in res.items()}
        sub_lb_cache[u] = res
        sub_lb_cache[u[::-1]] = res
        sub_lb_cache[iu] = inv_res
        sub_lb_cache[iu[::-1]] = inv_res
        return res

    def partition_lb_map(W: str, non_trivial_only: bool = False) -> Dict[int, int]:
        L = len(W)
        Q = word_q(W)
        dp: List[Dict[int, int]] = [{} for _ in range(L + 1)]
        dp[0][0] = 0
        for i in range(L):
            for j in range(i + 1, L + 1):
                if non_trivial_only and i == 0 and j == L:
                    continue
                m = get_sub_lb(W[i:j])
                for pe, pv in dp[i].items():
                    for te, tv in m.items():
                        ne, nv = pe + te, pv + tv
                        if ne not in dp[j] or nv < dp[j][ne]:
                            dp[j][ne] = nv
        return {e - Q: v for e, v in dp[L].items()}

    # 1A. 20 non-barrier single-interval gaps obstructed at natural offset:
    for w in ("B", "C", "BB", "CC", "AAAB", "BAAA", "AAAC", "CAAA"):
        n, q = word_w(w), word_q(w)
        assert q % 3 != 0 and (n - q) % 3 != 0
        req_v = -3 * (w.count("A") % 2)
        split_m = partition_lb_map(w, True)
        assert 0 not in split_m or split_m[0] > req_v

    for w in ("AB", "BA", "AC", "CA"):
        assert partition_lb_map(w)[0] == 3

    for w in ("AAB", "BAA", "AAC", "CAA"):
        q = word_q(w)
        assert partition_lb_map(w)[0] == 0
        assert not exact_guarded_single_tile_exists(w, q, 0)
        split_m = partition_lb_map(w, True)
        assert 0 not in split_m or split_m[0] >= 6

    for w in ("ABB", "BBA", "ACC", "CCA"):
        q = word_q(w)
        assert not exact_guarded_single_tile_exists(w, q, -3)
        split_m = partition_lb_map(w, True)
        assert 0 not in split_m or split_m[0] >= 3

    assert ("ABBA", 6) in vb.guarded and vb.guarded[("ABBA", 6)][1] == 0
    assert ("ACCA", 4) in vb.guarded and vb.guarded[("ACCA", 4)][1] == 0

    # 1B. Intra-gap & marked-seam ownership obstructions:
    for w in ("AAABB", "BBAAA"):
        assert 0 not in partition_lb_map(w)
    assert compute_menu(vb, "MAAABB")[2 - MENU_MIN_D][1] == -3
    for w in ("MAABBA", "MABBAA", "MBBAAA"):
        assert partition_lb_map(w)[2] >= 3
    assert compute_menu(vb, "BBAAAM")[2 - MENU_MIN_D][1] == -3
    for w in ("ABBAAM", "AABBAM", "AAABBM"):
        assert partition_lb_map(w)[2] >= 3

    # 1C. Pure-swap two-sided mark clouds A^v M_k A^u:
    for w in ("MA", "AM"):
        assert not partition_lb_map(w)
    for w in ("MAA", "AMA", "AAM"):
        m = partition_lb_map(w)
        assert m and all(v >= 6 for v in m.values())
    for w in ("MAAAA", "AMAAA", "AAMAA", "AAAMA", "AAAAM"):
        m = partition_lb_map(w)
        assert m and all(v >= 6 for v in m.values())
        if w not in ("MAAAA", "AAAAM"):
            assert 0 not in m and 1 not in m

    print(
        "[Suite 1 PASS] Unconditional Equation (1108) & cut-protection positional obstructions verified:\n"
        "  - 20/144 non-barrier single-interval gaps obstructed (8 phase-0, 4 price, 8 <=4-move cut-protection)\n"
        "  - Mark-seam ownership obstructed across all endpoint lengths (MAAABB=-3 vs MAABBA/MABBAA/MBBAAA>=+3; BBAAAM=-3 vs ABBAAM/AABBAM/AAABBM>=+3)\n"
        "  - Pure-swap two-sided mark clouds obstructed at v+u=1 (+INF) and v+u in {2,4} (V >= +6 for all d)"
    )


# ============================================================================
# Suite 2: Guarded Within-Gap Transport Algebra & Opposite-Edge Verification
# ============================================================================

def verify_suite2_within_gap_transport(vb: VerifiedBank) -> Tuple[List[str], List[str], List[str]]:
    p150: List[str] = []

    def gen_g(s: str, a: int, d: int, seen: int) -> None:
        if count_bc_runs(s) <= 1:
            p150.append(s)
        for ch in ("A", "B", "C"):
            na = (a + (1 if ch == "A" else 0)) % 6
            nd = (d + (1 if ch == "B" else (2 if ch == "C" else 0))) % 3
            bit = 1 << (3 * na + nd)
            if not (seen & bit):
                gen_g(s + ch, na, nd, seen | bit)

    gen_g("", 0, 0, 1)
    p150.sort()
    assert len(p150) == 150

    unm_tiles: List[str] = []
    for x in ("B", "BB", "C", "CC"):
        for a in range(6):
            for b in range(6):
                if a + b == 0:
                    continue
                w = "A" * a + x + "A" * b
                q = word_q(w)
                if (w, q) in vb.guarded and vb.guarded[(w, q)][1] <= 0:
                    assert q >= 3
                    assert vb.guarded[(w, q)][1] == -3 * ((a + b) % 2)
                    unm_tiles.append(w)
    assert len(unm_tiles) == 36

    c26: List[str] = []
    absorb_144 = two_sided_tot = two_sided_abs = split6_tot = split6_abs = 0
    for g in p150:
        bc_pos = [idx for idx, c in enumerate(g) if c in "BC"]
        is_pure_a = not bc_pos
        is_two_sided = (not is_pure_a) and bc_pos[0] > 0 and bc_pos[-1] + 1 < len(g)
        na = g.count("A")
        if is_two_sided:
            two_sided_tot += 1
        if not is_pure_a and na >= 6:
            split6_tot += 1

        has_bounded = False
        for ut in unm_tiles:
            pos = g.find(ut)
            if pos == -1:
                continue
            end_p = pos + len(ut)
            if all(c == "A" for c in g[:pos]) and all(c == "A" for c in g[end_p:]):
                if pos <= 3 and len(g) - end_p <= 3:
                    has_bounded = True
                    break
        if has_bounded:
            absorb_144 += 1
            if is_two_sided:
                two_sided_abs += 1
            if not is_pure_a and na >= 6:
                split6_abs += 1
        else:
            c26.append(g)

    assert absorb_144 == 124 and len(c26) == 26
    assert two_sided_tot == 100 and two_sided_abs == 100
    assert split6_tot == 60 and split6_abs == 60

    r8 = {"BA", "BAA", "BAAA", "BBA", "CA", "CAA", "CAAA", "CCA"}
    c38: List[str] = []
    for g in p150:
        bc_pos = [idx for idx, c in enumerate(g) if c in "BC"]
        if not bc_pos or bc_pos[-1] + 1 == len(g) or g in r8:
            c38.append(g)
    assert len(c38) == 38
    c38_set = set(c38)
    assert all(g in c38_set for g in c26)

    for x in ("B", "BB", "C", "CC"):
        for j in range(6):
            assert compute_menu(vb, "M" + "A" * j + x) == compute_menu(vb, x + "A" * j + "M")

    cloud_checked = 0
    for s in range(7):
        for v in range(s + 1):
            u = s - v
            mr = compute_menu(vb, "A" * v + "M" + "A" * u)
            cloud_checked += 1
            if s == 0:
                assert mr[0 - MENU_MIN_D][0] == 0 and mr[1 - MENU_MIN_D][0] == 0
            elif s in (3, 5, 6):
                cap = 3 * (s % 2)
                assert mr[0 - MENU_MIN_D][1] <= cap and mr[1 - MENU_MIN_D][1] <= cap
    assert cloud_checked == 28

    short_by_fib: Dict[Tuple[int, int], List[Tuple[List[List[int]], List[List[int]]]]] = {}
    for g0 in p150:
        if g0.count("A") < 6:
            short_by_fib.setdefault(fiber_f(g0), []).append(
                (compute_menu(vb, "M" + g0), compute_menu(vb, g0 + "M"))
            )
    s6_dom = 0
    for g in p150:
        if g.count("A") < 6:
            continue
        rL = compute_menu(vb, "M" + g)
        rR = compute_menu(vb, g + "M")
        ok = False
        for cL, cR in short_by_fib[fiber_f(g)]:
            domL = all(rL[d - MENU_MIN_D][1] <= cL[d - MENU_MIN_D][1] for d in range(-2, 5))
            domR = all(rR[d - MENU_MIN_D][1] <= cR[d - MENU_MIN_D][1] for d in range(-2, 5))
            if domL or domR:
                ok = True
                break
        if ok:
            s6_dom += 1
        else:
            assert g in ("AAAABAAAA", "AAAACAAAA")
    assert s6_dom == 58

    ng = 38
    cf9 = [f9_id(g) for g in c38]
    cap_p = [g.count("A") % 2 for g in c38]
    pair_m = [[compute_menu(vb, "M" + c38[i] + "M" + c38[j]) for j in range(ng)] for i in range(ng)]
    in_e38 = [[False] * ng for _ in range(ng)]
    e38: List[Tuple[int, int]] = []
    e38_ge6: List[Tuple[int, int]] = []
    for i in range(ng):
        for j in range(ng):
            if pair_m[i][j][1 - MENU_MIN_D][1] > 0:
                in_e38[i][j] = True
                e38.append((i, j))
                cap = 3 * ((cap_p[i] + cap_p[j]) % 2)
                if min(pair_m[i][j][1 - MENU_MIN_D][0], pair_m[i][j][1 - MENU_MIN_D][1]) > cap:
                    e38_ge6.append((i, j))

    # Extract compact non-INF tuple per pair for fast chk3:
    pair_nz = [
        [
            [(d, wf, pair_m[i][j][d - MENU_MIN_D][wf]) for d in range(-3, 6) for wf in (0, 1) if pair_m[i][j][d - MENU_MIN_D][wf] < INF]
            for j in range(ng)
        ]
        for i in range(ng)
    ]

    def chk3(iA: int, jA: int, iB: int, jB: int, iC: int, jC: int, cap: int) -> bool:
        rC = pair_m[iC][jC]
        for dA, wA, cA in pair_nz[iA][jA]:
            for dB, wB, cB in pair_nz[iB][jB]:
                dC = 3 - dA - dB
                if MENU_MIN_D <= dC <= MENU_MAX_D:
                    idxC = dC - MENU_MIN_D
                    if (wA | wB) == 1:
                        cC = min(rC[idxC][0], rC[idxC][1])
                    else:
                        cC = rC[idxC][1]
                    if cC < INF and cA + cB + cC <= cap:
                        return True
        return False

    opp_tot = opp_closed = opp_open = 0
    for y0, y1 in e38_ge6:
        for y3, y4 in e38_ge6:
            vy2 = [y2 for y2 in range(ng) if not in_e38[y1][y2] and not in_e38[y2][y3]]
            vy5 = [y5 for y5 in range(ng) if not in_e38[y4][y5] and not in_e38[y5][y0]]
            for y2 in vy2:
                for y5 in vy5:
                    fa = (cf9[y0] // 3 + cf9[y1] // 3 + cf9[y2] // 3 + cf9[y3] // 3 + cf9[y4] // 3 + cf9[y5] // 3) % 3
                    fd = (cf9[y0] % 3 + cf9[y1] % 3 + cf9[y2] % 3 + cf9[y3] % 3 + cf9[y4] % 3 + cf9[y5] % 3) % 3
                    if fa != 0 or fd != 0:
                        continue
                    opp_tot += 1
                    cap = 3 * ((cap_p[y0] + cap_p[y1] + cap_p[y2] + cap_p[y3] + cap_p[y4] + cap_p[y5]) % 2)
                    if chk3(y0, y1, y2, y3, y4, y5, cap) or chk3(y1, y2, y3, y4, y5, y0, cap):
                        opp_closed += 1
                    else:
                        c_str = f"M{c38[y0]}M{c38[y1]}M{c38[y2]}M{c38[y3]}M{c38[y4]}M{c38[y5]}"
                        assert solve_circle_bool(vb, c_str, cap)
                        opp_open += 1

    assert len(e38) == 667 and len(e38_ge6) == 238
    assert opp_tot == 382140 and opp_closed == 334500 and opp_open == 47640

    print(
        "[Suite 2 PASS] Guarded within-gap transport algebra & C_38^6 opposite-edge theorem verified:\n"
        "  - 11 unmarked natural-offset orbits (36 charts) reduce 124/144 gaps (100/100 two-sided, 60/60 split-6) with u,v <= 3\n"
        "  - Dihedral reflection on 24 G_30 gaps, 28 pure-swap mark clouds (0<=v+u<=6), and 58/60 split-6 dominance verified\n"
        f"  - C_38 opposite edges: |E_38|={len(e38)} -> |E_{{38,>=6}}|={len(e38_ge6)} | "
        f"{opp_tot} cores certified ({opp_closed} closed + {opp_open} open)"
    )
    return p150, c26, c38


# ============================================================================
# Suite 3: 334,770,724-Core Arbitrary Left/Right Seam-Choice Theorem (C_38^6)
# ============================================================================

def verify_suite3_c38_six_mark(vb: VerifiedBank, c26: List[str], c38: List[str]) -> None:
    ng = 38
    nh = ng * ng * ng  # 54,872
    nxt = vb.nxt
    specs_short: List[List[Tuple[int, int, int]]] = [
        [(de, pr, wide) for de, pr, wide, _, _ in sp_list] for sp_list in vb.specs
    ]
    has_out = vb.has_out

    def step_str(st: List[Tuple[int, int, int, int]], pc_ids: Sequence[int]) -> List[Tuple[int, int, int, int]]:
        cur = st
        for cid in pc_ids:
            best_map: Dict[Tuple[int, int, int], int] = {}
            for u, de, wf, pr in cur:
                v = nxt[u][cid]
                if v == -1:
                    continue
                for s_de, s_pr, s_w in specs_short[v]:
                    nde = de + s_de
                    if -9 <= nde <= 12:
                        npr = -15 if pr + s_pr < -15 else pr + s_pr
                        if npr <= 18:
                            k0 = (0, nde, wf | s_w)
                            old = best_map.get(k0)
                            if old is None or npr < old:
                                best_map[k0] = npr
                if has_out[v]:
                    kv = (v, de, wf)
                    old = best_map.get(kv)
                    if old is None or pr < old:
                        best_map[kv] = pr
            if not best_map:
                return []
            cur = [(u, de, wf, pr) for (u, de, wf), pr in best_map.items()]
        return cur

    af9 = [f9_id(g) for g in c38]
    aap = [g.count("A") % 2 for g in c38]
    c26_set = set(c26)
    in_c26 = [1 if g in c26_set else 0 for g in c38]
    in_g30 = [
        1 if (all(c == "A" for c in g) or g[-1] in "BC") else 0
        for g in c38
    ]
    mg_str = ["M" + g for g in c38]
    mg_ids = [tuple(ch_id(c) for c in s) for s in mg_str]

    half_s = [""] * nh
    left_st: List[List[Tuple[int, int, int, int]]] = [[] for _ in range(nh)]
    half_c26 = [0] * nh
    half_g30 = [0] * nh
    grp_ids: List[List[int]] = [[] for _ in range(18)]
    pos_in_grp = [0] * nh
    act_u: Set[int] = set()

    init_st = [(0, 0, 0, 0)]
    for i in range(ng):
        s1 = step_str(init_st, mg_ids[i])
        f_i_a, f_i_d = af9[i] // 3, af9[i] % 3
        for j in range(ng):
            s2 = step_str(s1, mg_ids[j])
            f_ij_a = f_i_a + af9[j] // 3
            f_ij_d = f_i_d + af9[j] % 3
            s_ij = mg_str[i] + mg_str[j]
            c26_ij = in_c26[i] & in_c26[j]
            g30_ij = in_g30[i] & in_g30[j]
            ap_ij = aap[i] + aap[j]
            base_ij = (i * ng + j) * ng
            for k in range(ng):
                hid = base_ij + k
                half_s[hid] = s_ij + mg_str[k]
                lst = step_str(s2, mg_ids[k])
                left_st[hid] = lst
                half_c26[hid] = c26_ij & in_c26[k]
                half_g30[hid] = g30_ij & in_g30[k]
                for u, _, _, _ in lst:
                    act_u.add(u)
                f = 3 * ((f_ij_a + af9[k] // 3) % 3) + ((f_ij_d + af9[k] % 3) % 3)
                ap = (ap_ij + aap[k]) & 1
                grp = 2 * f + ap
                pos_in_grp[hid] = len(grp_ids[grp])
                grp_ids[grp].append(hid)

    u_list = sorted(act_u)
    u_dense = {u: idx for idx, u in enumerate(u_list)}
    nu = len(u_list)
    assert nu == 563

    rem_specs: Dict[str, List[Tuple[int, int, int, int]]] = {}
    max_rem_len = 0
    chs = ("A", "B", "C", "M")
    for uid, u0 in enumerate(u_list):
        if u0 == 0:
            continue

        def dfs_rem(u: int, s: str, uid_cur: int = uid) -> None:
            nonlocal max_rem_len
            for c_idx in range(4):
                v = nxt[u][c_idx]
                if v == -1:
                    continue
                ns = s + chs[c_idx]
                if specs_short[v]:
                    if len(ns) > max_rem_len:
                        max_rem_len = len(ns)
                    lst_r = rem_specs.setdefault(ns, [])
                    for s_de, s_pr, s_w in specs_short[v]:
                        lst_r.append((uid_cur, s_de, s_pr, s_w))
                dfs_rem(v, ns, uid_cur)

        dfs_rem(u0, "")

    # Suffix-shared right-to-left tail DP: tail1[g5] and tail2[g4][g5]!
    def extend_tail(
        pref_ids: Tuple[int, ...],
        suf_ids: Tuple[int, ...],
        suf_tails: List[List[Tuple[int, int, int]]],
    ) -> List[List[Tuple[int, int, int]]]:
        P = len(pref_ids)
        full = pref_ids + suf_ids
        R = len(full)
        res: List[List[Tuple[int, int, int]]] = [[] for _ in range(P)] + [suf_tails[0]]
        for p in range(P - 1, -1, -1):
            best0 = [INF] * 24
            best1 = [INF] * 24
            u = 0
            for q in range(p, R):
                u = nxt[u][full[q]]
                if u == -1:
                    break
                sp_u = specs_short[u]
                if not sp_u:
                    continue
                tl_vec = res[q + 1] if q + 1 <= P else suf_tails[q + 1 - P]
                if not tl_vec:
                    continue
                for s_de, s_pr, s_w in sp_u:
                    for td, tf, tv in tl_vec:
                        nd = td + s_de + 10
                        if 0 <= nd <= 23:
                            nv = -15 if s_pr + tv < -15 else s_pr + tv
                            if nv <= 18:
                                if (tf | s_w) == 1:
                                    if nv < best1[nd]:
                                        best1[nd] = nv
                                else:
                                    if nv < best0[nd]:
                                        best0[nd] = nv
            rp: List[Tuple[int, int, int]] = []
            for d_i in range(24):
                if best0[d_i] < INF:
                    rp.append((d_i - 10, 0, best0[d_i]))
                if best1[d_i] < INF:
                    rp.append((d_i - 10, 1, best1[d_i]))
            res[p] = rp
        return res

    empty_tails: List[List[Tuple[int, int, int]]] = [[(0, 0, 0)]]
    tail1 = [extend_tail(mg_ids[g5], (), empty_tails) for g5 in range(ng)]
    tail2: List[List[List[List[Tuple[int, int, int]]]]] = [[[] for _ in range(ng)] for _ in range(ng)]
    ids2: List[List[Tuple[int, ...]]] = [[() for _ in range(ng)] for _ in range(ng)]
    for g4 in range(ng):
        for g5 in range(ng):
            ids2[g4][g5] = mg_ids[g4] + mg_ids[g5]
            t45 = extend_tail(mg_ids[g4], mg_ids[g5], tail1[g5])
            tail2[g4][g5] = t45[:-1] + tail1[g5]

    # Pre-index left states for cap=0 (apL==apR) and cap=3 (apL!=apR) against prefix-OR right table!
    left_keys_cap0: List[List[int]] = [
        [((u_dense[u] * 22 + (de + 9)) * 2 + wf) * 12 + (15 - pr) // 3 for u, de, wf, pr in lst if pr <= 15]
        for lst in left_st
    ]
    left_keys_cap3: List[List[int]] = [
        [((u_dense[u] * 22 + (de + 9)) * 2 + wf) * 12 + (18 - pr) // 3 for u, de, wf, pr in lst]
        for lst in left_st
    ]

    u0_dense = u_dense.get(0, -1)
    rem_id_map: Dict[str, int] = {}
    rem_by_id: List[List[Tuple[int, int, int, int]]] = [[(u0_dense, 0, 0, 0)] if u0_dense != -1 else []]
    for sub_str, rsp_list in rem_specs.items():
        rem_id_map[sub_str] = len(rem_by_id)
        rem_by_id.append(rsp_list)
    n_subs = len(rem_by_id)

    left_win = [[0, 0] for _ in range(nh)]
    pass_s0 = c26_tot = g30_tot = 0
    miss_s0: List[Tuple[int, int]] = []
    rmask_len = nu * 22 * 2 * 12

    for rgrp in range(18):
        apR = rgrp & 1
        fR = rgrp >> 1
        fL = 3 * ((3 - fR // 3) % 3) + ((3 - fR % 3) % 3)
        rids = grp_ids[rgrp]
        nr = len(rids)
        sub_masks: List[Dict[Tuple[int, int, int], int]] = [{} for _ in range(n_subs)]
        active_subs: Set[int] = set()
        rem_get = rem_id_map.get

        for ri, rid in enumerate(rids):
            bit = 1 << ri
            g3 = rid // (ng * ng)
            rem_id = rid % (ng * ng)
            g4, g5 = rem_id // ng, rem_id % ng
            rs = half_s[rid]
            R = len(rs)
            t45 = tail2[g4][g5]
            t3 = extend_tail(mg_ids[g3], ids2[g4][g5], t45)
            P3 = len(mg_ids[g3])

            if u0_dense != -1 and t3[0]:
                d0 = sub_masks[0]
                active_subs.add(0)
                for k_t in t3[0]:
                    d0[k_t] = d0.get(k_t, 0) | bit

            lim_q = R if R < max_rem_len else max_rem_len
            for q in range(lim_q):
                sid = rem_get(rs[: q + 1])
                if sid is None:
                    continue
                tl_vec = t3[q + 1] if q + 1 < P3 else t45[q + 1 - P3]
                if not tl_vec:
                    continue
                ds = sub_masks[sid]
                active_subs.add(sid)
                for k_t in tl_vec:
                    ds[k_t] = ds.get(k_t, 0) | bit

        rmask = [0] * rmask_len
        act_bases: Set[int] = set()
        for sid in active_subs:
            rsp_list = rem_by_id[sid]
            t_items = list(sub_masks[sid].items())
            for r_uid, r_de, r_pr, r_w in rsp_list:
                uid_off = r_uid * 22
                for (td, tf, tv), tmask in t_items:
                    de_l = 3 - (td + r_de)
                    if -9 <= de_l <= 12:
                        nv = -15 if r_pr + tv < -15 else r_pr + tv
                        if nv <= 18:
                            r_pidx = (nv + 15) // 3
                            base_u = (uid_off + (de_l + 9)) * 2
                            b1 = (base_u + 1) * 12
                            rmask[b1 + r_pidx] |= tmask
                            act_bases.add(b1)
                            if (tf | r_w) == 1:
                                b0 = base_u * 12
                                rmask[b0 + r_pidx] |= tmask
                                act_bases.add(b0)

        for base_k in act_bases:
            acc = rmask[base_k]
            for p in range(1, 12):
                acc |= rmask[base_k + p]
                rmask[base_k + p] = acc

        r_c26 = sum(half_c26[rid] for rid in rids)
        r_g30 = sum(half_g30[rid] for rid in rids)
        full_mask = (1 << nr) - 1

        for apL in (0, 1):
            lgrp = 2 * fL + apL
            keys_arr = left_keys_cap3 if (apL ^ apR) else left_keys_cap0
            for lid in grp_ids[lgrp]:
                if half_c26[lid]:
                    c26_tot += r_c26
                if half_g30[lid]:
                    g30_tot += r_g30
                m = 0
                for k_idx in keys_arr[lid]:
                    m |= rmask[k_idx]
                left_win[lid][apR] = m
                if m == full_mask:
                    pass_s0 += nr
                else:
                    ok_cnt = m.bit_count()
                    pass_s0 += ok_cnt
                    bad = (~m) & full_mask
                    while bad:
                        lowbit = bad & -bad
                        bi = lowbit.bit_length() - 1
                        miss_s0.append((lid, rids[bi]))
                        bad ^= lowbit

    pass_mrot = pass_irot = 0
    for lid, rid in miss_s0:
        g = [
            lid // (ng * ng),
            (lid // ng) % ng,
            lid % ng,
            rid // (ng * ng),
            (rid // ng) % ng,
            rid % ng,
        ]
        ap_tot = (aap[g[0]] + aap[g[1]] + aap[g[2]] + aap[g[3]] + aap[g[4]] + aap[g[5]]) & 1
        ok_m = False
        for r in range(1, 6):
            nl = (g[r] * ng + g[(r + 1) % 6]) * ng + g[(r + 2) % 6]
            nr_id = (g[(r + 3) % 6] * ng + g[(r + 4) % 6]) * ng + g[(r + 5) % 6]
            apR2 = (aap[g[(r + 3) % 6]] + aap[g[(r + 4) % 6]] + aap[g[(r + 5) % 6]]) & 1
            if (left_win[nl][apR2] >> pos_in_grp[nr_id]) & 1:
                ok_m = True
                break
        if ok_m:
            pass_mrot += 1
        else:
            assert solve_circle_bool(vb, half_s[lid] + half_s[rid], 3 * ap_tot)
            pass_irot += 1

    assert pass_s0 == 333461791 and pass_mrot == 1308300 and pass_irot == 633
    assert pass_s0 + pass_mrot + pass_irot == 334770724
    assert g30_tot == 81010368 and c26_tot == 34325824

    for hc in (
        "MAAMAMBMBMAAMBA",
        "MAABAAAAMABAAMCCMAABAAAAMABAAMCC",
        "MAAAABAAAAMBMCMBMCMB",
        "MAAAACAAAAMBMCMBMCMC",
        "MAAAAABBAAAAAMAAAAACCAAAAAMMMMM",
        "MAABBAMCCAAMAAMAMAA",
    ):
        fa, fd = fiber_f(hc)
        if fa in (0, 3) and fd == 0 and hc.count("M") == 6:
            assert solve_circle_bool(vb, hc, 3 * (hc.count("A") % 2))

    print(
        "[Suite 3 PASS] Exhaustive 334,770,724-core C_38^6 = (G_30 U R_8)^6 theorem verified:\n"
        f"  - Seam 0 open-seam bitset: {pass_s0} | Mark-origin rotation: {pass_mrot} "
        f"| Intra-gap origin: {pass_irot} (0 failures)\n"
        "  - Certified subsets: all 81,010,368 G_30^6 cores + all 34,325,824 irreducible non-barrier C_26^6 cores"
    )


# ============================================================================
# Suite 4: Linear-Time m(G) <= 1 Recognition (1111) & Two-Sided Raw Reduction
# ============================================================================

def min_triple_runs_1111(g: str) -> int:
    n = len(g)
    pf = [0] * (n + 1)
    a = d = 0
    for i, ch in enumerate(g):
        if ch == "A":
            a = (a + 1) % 6
        elif ch == "B":
            d = (d + 1) % 3
        elif ch == "C":
            d = (d + 2) % 3
        else:
            raise AssertionError(ch)
        pf[i + 1] = 3 * a + d
    BIG = 999999
    dp = [[BIG, BIG, BIG] for _ in range(n + 1)]
    best_fib = [[BIG, BIG, BIG] for _ in range(18)]
    dp[0][0] = 0
    for i in range(n + 1):
        f = pf[i]
        for k in range(3):
            if best_fib[f][k] < dp[i][k]:
                dp[i][k] = best_fib[f][k]
            if dp[i][k] < best_fib[f][k]:
                best_fib[f][k] = dp[i][k]
        if i == n:
            break
        ck = 0 if g[i] == "A" else (1 if g[i] == "B" else 2)
        for pk in range(3):
            if dp[i][pk] == BIG:
                continue
            add_r = 1 if (ck != 0 and ck != pk) else 0
            if dp[i][pk] + add_r < dp[i + 1][ck]:
                dp[i + 1][ck] = dp[i][pk] + add_r
    return min(dp[n])


def brute_min_pure_runs(g: str) -> int:
    n = len(g)
    pf = [0] * (n + 1)
    a = d = 0
    for i, ch in enumerate(g):
        if ch == "A":
            a = (a + 1) % 6
        elif ch == "B":
            d = (d + 1) % 3
        elif ch == "C":
            d = (d + 2) % 3
        pf[i + 1] = 3 * a + d
    best = 999
    for mask in range(1 << n):
        prev = 0
        ok = True
        r = lk = 0
        for i in range(n):
            if (mask >> i) & 1:
                if i > prev and pf[i] != pf[prev]:
                    ok = False
                    break
                ck = 0 if g[i] == "A" else (1 if g[i] == "B" else 2)
                if ck != 0 and ck != lk:
                    r += 1
                lk = ck
                prev = i + 1
        if ok and prev < n and pf[n] != pf[prev]:
            ok = False
        if ok and r < best:
            best = r
    return best


def reduce_to_p150_gap(
    raw_gap: str, p150_by_fib: Dict[Tuple[int, int], List[str]]
) -> Tuple[str, List[Tuple[int, str]]]:
    n = len(raw_gap)
    pref_f: List[Tuple[int, int]] = [(0, 0)]
    a = d = 0
    for ch in raw_gap:
        if ch == "A":
            a = (a + 1) % 6
        elif ch == "B":
            d = (d + 1) % 3
        elif ch == "C":
            d = (d + 2) % 3
        else:
            raise AssertionError(ch)
        pref_f.append((a, d))
    for tgt in p150_by_fib[pref_f[n]]:
        T = len(tgt)
        dp = [[-2] * (n + 1) for _ in range(T + 1)]
        dp[0][0] = -1
        for t in range(T + 1):
            first_seen: Dict[Tuple[int, int], int] = {}
            dpt = dp[t]
            for i in range(n + 1):
                pf_i = pref_f[i]
                if dpt[i] != -2 and pf_i not in first_seen:
                    first_seen[pf_i] = i
                elif dpt[i] == -2 and pf_i in first_seen:
                    dpt[i] = first_seen[pf_i]
            if t < T:
                dpt1 = dp[t + 1]
                tc = tgt[t]
                for i in range(n):
                    if dpt[i] != -2 and raw_gap[i] == tc and dpt1[i + 1] == -2:
                        dpt1[i + 1] = i
        if dp[T][n] != -2:
            kept_pos: List[int] = []
            ct, ci = T, n
            while ct > 0 or ci > 0:
                if ct > 0 and ci > 0 and raw_gap[ci - 1] == tgt[ct - 1] and dp[ct][ci] == ci - 1:
                    kept_pos.append(ci - 1)
                    ct -= 1
                    ci -= 1
                else:
                    pi = dp[ct][ci]
                    assert 0 <= pi < ci and pref_f[pi] == pref_f[ci]
                    ci = pi
            kept_pos.reverse()
            erasures: List[Tuple[int, str]] = []
            prev = 0
            for t, kp in enumerate(kept_pos):
                if kp > prev:
                    er = raw_gap[prev:kp]
                    assert fiber_f(er) == (0, 0)
                    erasures.append((t, er))
                prev = kp + 1
            if prev < n:
                er = raw_gap[prev:]
                assert fiber_f(er) == (0, 0)
                erasures.append((T, er))
            return tgt, erasures
    raise AssertionError(f"failed to reduce {raw_gap}")


def verify_suite4_recognizer_and_reduction(p150: List[str]) -> None:
    p150_by_fib: Dict[Tuple[int, int], List[str]] = {}
    for g in p150:
        p150_by_fib.setdefault(fiber_f(g), []).append(g)

    checked = m_le1 = 0

    def dfs(s: str) -> None:
        nonlocal checked, m_le1
        m_dp = min_triple_runs_1111(s)
        m_bf = brute_min_pure_runs(s)
        assert m_dp == m_bf
        checked += 1
        if m_dp <= 1:
            m_le1 += 1
            red, ers = reduce_to_p150_gap(s, p150_by_fib)
            em = dict(ers)
            rec = "".join(em.get(i, "") + red[i] for i in range(len(red))) + em.get(len(red), "")
            assert rec == s
        if len(s) == 7:
            return
        for c in ("A", "B", "C"):
            dfs(s + c)

    dfs("")
    assert checked == 3280 and m_le1 == 1736

    for raw, exp_red in (
        ("BBBBAAAAAAA", "BA"),
        ("AAAABBBBAAAA", "AAAABAAAA"),
        ("ABBBBBA", "ABBA"),
        ("AAAAACCCCCAAAAA", "AAAAACCAAAAA"),
    ):
        assert min_triple_runs_1111(raw) == 1
        red, ers = reduce_to_p150_gap(raw, p150_by_fib)
        assert red == exp_red and ers

    print(
        "[Suite 4 PASS] Linear-time m(G) <= 1 recognizer (1111) & constructive P_150 reduction verified:\n"
        "  - Exact agreement with brute-force F=(0,0) erasure on all 3,280 words of length <= 7 (1,736 with m(G) <= 1)\n"
        "  - Constructive splice reduction verified on all 1,736 m(G) <= 1 words + split-six-swap raw gaps"
    )


# ============================================================================
# Suite 5: End-to-End Physical S_N Lifting Replays Across All Regimes
# ============================================================================

def build_neutral_loop_chart(vb: VerifiedBank, z: str) -> Chart191:
    assert fiber_f(z) == (0, 0)
    if not z:
        return ([], 0, [], [])
    qz = word_q(z)
    if (z, qz) in vb.unmarked_lift:
        return vb.unmarked_lift[(z, qz)]
    for p in range(1, len(z)):
        a, b = z[:p], z[p:]
        if fiber_f(a) == (0, 0) and (a, word_q(a)) in vb.unmarked_lift:
            jt = join_two(vb.unmarked_lift[(a, word_q(a))], build_neutral_loop_chart(vb, b))
            assert verify_chart_191(jt) <= 0
            return jt
    raise AssertionError(f"cannot factor neutral loop {z}")


def verify_lifted_physical_board(
    vb: VerifiedBank, core: str, neutral_ins: Sequence[Tuple[int, str]]
) -> int:
    fa, fd = fiber_f(core)
    assert fa in (0, 3) and fd == 0 and core.count("M") == 6
    na_core = core.count("A")
    cap = 3 * (na_core % 2)

    rot_sites_core, tiles_spec = reconstruct_circle_partition(vb, core, cap)
    L = len(core)
    ins_by_letter: Dict[int, str] = {}
    for idx, z in neutral_ins:
        assert 0 <= idx < L and fiber_f(z) == (0, 0)
        ins_by_letter[idx] = ins_by_letter.get(idx, "") + z

    rot_let = acc_s = 0
    while rot_let < L and acc_s != rot_sites_core:
        acc_s += letter_w(core[rot_let])
        rot_let += 1
    assert acc_s == rot_sites_core

    lifted_tiles: List[Chart191] = []
    raw_parts: List[str] = []
    cur_let = 0
    for tw, te, tch in tiles_spec:
        if tw == "MMM" and te in (0, 3):
            sub_e = te // 3
            for m_i in range(3):
                orig_idx = (rot_let + cur_let + m_i) % L
                z = ins_by_letter.get(orig_idx, "")
                if z:
                    raw_parts.append(z)
                    lifted_tiles.append(build_neutral_loop_chart(vb, z))
                raw_parts.append("M")
                lifted_tiles.append(([0], sub_e, [], []))
            cur_let += 3
            continue
        t_cuts = boundaries(tw)
        tile_ins: List[Tuple[int, Chart191]] = []
        for k, ch in enumerate(tw):
            orig_idx = (rot_let + cur_let + k) % L
            z = ins_by_letter.get(orig_idx, "")
            if z:
                raw_parts.append(z)
                if k == 0:
                    lifted_tiles.append(build_neutral_loop_chart(vb, z))
                else:
                    tile_ins.append((t_cuts[k], build_neutral_loop_chart(vb, z)))
            raw_parts.append(ch)
        cur_let += len(tw)
        lifted_tiles.append(insert_many_191(tch, tile_ins))
    assert cur_let == L

    raw_rot = "".join(raw_parts)
    N = word_w(raw_rot)
    b = word_q(raw_rot) + 3
    assert b % 3 == 0 and (N - b) % 3 == 0
    moves = compose_circle_191(N, b, lifted_tiles)
    sig_raw = perm_word(raw_rot)
    board = [(sig_raw[i] + b) % N for i in range(N)]
    assert apply_circ(board, moves) == list(range(N))

    J = len(moves)
    charge = 3 * J - b * (N - b)
    assert raw_rot.count("A") % 2 == na_core % 2
    assert charge <= cap
    assert J <= cap_b_n(N)
    return N


def verify_suite5_physical_replays(vb: VerifiedBank) -> None:
    cases: Tuple[Tuple[str, Sequence[Tuple[int, str]]], ...] = (
        ("MAAMAMBMBMAAMBA", ()),
        ("MAAMAMBMBMAAMBA", ((2, "BC"), (8, "BBB"), (13, "AAAAABAC"))),
        ("MBAMCAMBAMCAMAMA", ((1, "BBB"), (7, "CCC"), (13, "BBCC"))),
        ("MBAAMCAAMBAAMCAAMAM", ((2, "BCBC"), (10, "AAAAAA"))),
        ("MBAAAMCAAAMBAAAMCAAAMM", ((3, "BBB"), (12, "AAAAABAC"))),
        ("MBBAMCCAMBBAMCCAMAMA", ((2, "CB"), (9, "BBCC"))),
        ("MAMAMABMAMAMCA", ()),
        ("MAMAMABMAMAMCA", ((3, "BBB"), (11, "AAAAABAC"))),
        ("MMBMCAAAMAACCMBBAM", ((4, "BC"), (13, "CCC"))),
        ("MMBAMAAMCCMAAMAB", ((2, "BBCC"), (10, "BCBC"))),
        ("MABBAMACCAMAAMMM", ()),
        ("MABBAMACCAMAAMMM", ((2, "BBB"), (3, "BC"), (7, "CCC"), (8, "AAAAABAC"))),
        ("MAABBAMACCAAMMMM", ((3, "BBCC"), (9, "BCBC"))),
        ("MABBAAAMACCAAAMAMMM", ((2, "AAAAAA"), (10, "BBB"))),
        ("MAABBAAAMAACCAAAMAAMMM", ((4, "BC"), (12, "AAAAABAC"))),
        ("MABBAMACCAMAAAMAAMM", ((2, "BBB"), (8, "CCC"))),
        ("MAABAAAAMABAAMCCMAABAAAAMABAAMCC", ()),
        ("MAABAAAAMABAAMCCMAABAAAAMABAAMCC", ((3, "BC"), (14, "BBB"), (25, "AAAAABAC"))),
        ("MAAAABAAAAMAAAACAAAAMAAMMM", ()),
        ("MAAAABAAAAMAAAACAAAAMAAMMM", ((5, "BBB"), (6, "BCBC"), (16, "CCC"))),
        ("MAAAACAAAAMAAAABAAAAMAAMMM", ((5, "CCC"), (16, "BBCC"))),
        ("MAAAAABBAAAAAMAAAAACCAAAAAMAAAAMMM", ((6, "BBB"), (7, "BC"), (20, "AAAAABAC"))),
        ("MAAAAABAAAAAMAAAAACAAAAAMAAAAMMM", ((6, "BCBC"), (19, "AAAAAA"))),
        ("MAAABAAAMAAACAAAMMMM", ((4, "BBB"), (12, "CCC"))),
        ("MABAAAMAAABAMAACCAAMMM", ((2, "BC"), (9, "BBB"))),
        ("MABAAAMAABAAMAACCAAMMM", ((3, "BBCC"), (11, "CCC"))),
        ("MABAAAAMAABAMAACCAAMMM", ((2, "AAAAABAC"), (10, "BCBC"))),
        ("MABAAAMAAABAMAACCAMAMM", ((4, "BBB"), (13, "AAAAAA"))),
        ("MBMCMBMCMBMC", ()),
        ("MBMCMBMCMBMC", ((1, "BC"),)),
        ("MBMCMBMCMBMC", ((1, "BBB"),)),
        ("MBMCMBMCMBMC", ((1, "BC"), (4, "CB"), (8, "BBB"))),
        ("MMBAMMCAMAAMAA", ((3, "BCBC"), (9, "BBCC"))),
        ("MMBBAMMCCAMAAMAA", ((3, "BBB"), (10, "AAAAABAC"))),
        ("MAMBAAAMAABBMCCAMBBMAAAAA", ((3, "BC"), (13, "CCC"))),
        ("MAMBAAAMAABBMCCAMCAMAAAA", ((4, "BBB"), (16, "BBCC"))),
        ("MAAMAAMAAMAAABMMCAAA", ((2, "BCBC"), (15, "AAAAABAC"))),
        ("MMABMAACMMCAAMBA", ((3, "BBB"), (12, "BC"))),
        ("MMAAMABMMCAMAA", ((4, "CCC"), (10, "AAAAAA"))),
        ("MMBAAMAMAAMCCMAB", ((2, "BC"), (9, "BBB"), (14, "BBCC"))),
    )
    assert len(cases) == 40
    max_n = max(verify_lifted_physical_board(vb, c, ins) for c, ins in cases)
    assert max_n == 99
    assert cap_b_n(21) == 38 and cap_b_n(24) == 49

    print(
        "[Suite 5 PASS] End-to-end physical S_N lifting replays verified:\n"
        f"  - All {len(cases)} lifted physical boards (up to N = {max_n}) sorted to identity "
        "within 3J - b(N-b) <= 3(#A mod 2) and J <= (N^2+15)//12"
    )


def main() -> None:
    t0 = time.perf_counter()
    print(
        "========================================================================\n"
        "Task AGY-25 Standalone Python Verifier: Within-Gap Triple-Interval Transport\n"
        "========================================================================"
    )
    vb = VerifiedBank()
    assert len(vb.guarded) == 1401 and len(vb.unmarked_lift) == 13
    print(
        f"[Init PASS] Verified 376 dihedral_4 seed orbits -> {len(vb.guarded)} "
        f"boundary-protected (191) charts + {len(vb.unmarked_lift)} neutral loop lifting charts"
    )

    verify_suite1_obstructions(vb)
    p150, c26, c38 = verify_suite2_within_gap_transport(vb)
    verify_suite3_c38_six_mark(vb, c26, c38)
    verify_suite4_recognizer_and_reduction(p150)
    verify_suite5_physical_replays(vb)

    secs = time.perf_counter() - t0
    print(
        "========================================================================\n"
        f"ALL 5 AGY-25 VERIFICATION SUITES PASSED PERFECTLY in {secs:.2f}s!\n"
        "========================================================================"
    )


if __name__ == "__main__":
    main()
