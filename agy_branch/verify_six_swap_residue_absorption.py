"""Standalone stdlib-only Python verifier for AGY-23:
Open Boundary States, Twelve-Interval (MA)^6 Residue Closure, and Two-Stage Six-Swap Absorption.

Main Theorems Certified:
  [Theorem 1] Open Half-Circle Boundary-State Law & Closed 3+3 Obstruction:
    Every phase-0 ordinary (191) chart (W, e) satisfies V(W, e) === 3 * #A(W) (mod 6).
    On Codex's benchmark (B^{3t+1}A, A, A, C^{3t+1}A, A, A) (reduced core MBAMAMAMCAMAMA),
    every one of the 34 cyclic 3+3 closed swap splits (P_L, P_R) has exact minimum
    V(P_L) + V(P_R) = +6 > 0 across all 34 splits. Enlarging the half-circle seam state to
    B_open = (u_mid, Delta_L, delta_L, wide_L, V_L) with an unfinished cross-seam tile prefix
    u_mid shifts 3+3 odd swap parities to 2+4 even swap parities (MBAMA@3 + MAMCAMAMA@9),
    achieving charge 0 (48, 147, 300, 507 = B_{24+18t} - 1 turns for t = 0, 1, 2, 3).

  [Theorem 2] Complete Twelve-Interval Nonzero-Residue Closure on (MA)^6 (Upgrading (1101a)):
    A 45-orbit (158-chart) dihedral_4-closed all-boundary-protected (191) bank closes ALL
    81,380,209 / 81,380,209 (100%) residue-balanced 12-tuples (g_0, ..., g_{11}) in
    {eps, B, BB, C, CC}^{12} (covering 0, 2, 3, ..., 12 nonzero residues), plus arbitrary
    even-neutral F = (0,0) decorations at every letter boundary, at charge <= 0 (d_4(R_b sigma) <= B_N)
    at the central rotation b = q(sigma) + 3.

  [Theorem 3] 9-State H-Coset Reduction, AAA@3 Two-Cut Obstruction, & Two-Stage Six-Swap Absorption:
    (a) Projecting (1099) prefix fibers to (Z_6 x Z_3)/H =~ Z_3 x Z_3 (9 states) reduces all
        H-coset-simple gap paths to 249 paths (max length 8, max #A = 6, max width 22).
    (b) On AAA@3 (w = 6, e = 3), cuts {0, 2} alone and {0, 4} alone achieve V = +3 (4 moves),
        whereas exhaustive Pareto cut-frontier BFS proves {0, 2, 4} simultaneously has NO chart
        of <= 6 moves (hence V >= +15). Meanwhile, a 47-orbit (160-chart) unmarked bank proves
        528 / 528 non-AAA simple odd F = (3,0) paths admit an all-boundary-protected aligned
        (3 | e_t) or co-aligned (3 | (n_t - e_t)) partition at V <= +3, with 460 strong paths at V <= -3.
    (c) Paired strong + arbitrary raw F = (3,0) factors reinsert via guarded Stage-A (121) restoration
        inside Y_1 (V <= -3) + direct raw Stage-B (1096) synthesis on Y_2_tilde (V <= +3 even when
        Y_2 = AAA has BOTH interior cuts occupied!) at net charge <= 0.
    (d) All 18 local 2-swap words {A,A,B}@3, {A,A,C}@4, {A,A,B,B}, {A,A,C,C} achieve V = 0 with all
        boundaries protected, and cross-gap parity absorption closes M B A^{3k+1} M A M A M C A^{3m+1} M A M A.

Run:
  python3 -B -W error verify_six_swap_residue_absorption.py
"""

from __future__ import annotations

from collections import defaultdict
from itertools import permutations
import random
import time

LETTER_W = {"A": 2, "B": 3, "C": 3, "M": 1}
LETTER_Q = {"A": 1, "B": 2, "C": 1, "M": 0}
CH_ID = {"A": 0, "B": 1, "C": 2, "M": 3}


def b_cap(n: int) -> int:
    return (n * n + 15) // 12


def word_w(w: str) -> int:
    return sum(LETTER_W[c] for c in w)


def word_q(w: str) -> int:
    return sum(LETTER_Q[c] for c in w)


def fiber_f(w: str) -> tuple[int, int]:
    a = d = 0
    for c in w:
        if c == "A":
            a = (a + 1) % 6
        elif c == "B":
            d = (d + 1) % 3
        elif c == "C":
            d = (d + 2) % 3
    return a, d


def perm_word(w: str) -> list[int]:
    p: list[int] = []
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
            raise AssertionError(f"Unknown letter {c}")
    return p


def boundaries(w: str) -> list[int]:
    cuts: list[int] = []
    s = 0
    for c in w:
        cuts.append(s)
        s += LETTER_W[c]
    return cuts


def rot_linear_inplace(p: list[int], mv: int) -> None:
    s = abs(mv) - 1
    assert 0 <= s and s + 4 <= len(p)
    if mv > 0:
        p[s], p[s + 1], p[s + 2], p[s + 3] = p[s + 1], p[s + 2], p[s + 3], p[s]
    else:
        p[s], p[s + 1], p[s + 2], p[s + 3] = p[s + 3], p[s], p[s + 1], p[s + 2]


def apply_circ(p: list[int], mvs: list[int] | tuple[int, ...]) -> list[int]:
    out = list(p)
    n = len(out)
    for mv in mvs:
        s = (abs(mv) - 1) % n
        i0, i1, i2, i3 = s, (s + 1) % n, (s + 2) % n, (s + 3) % n
        if mv > 0:
            out[i0], out[i1], out[i2], out[i3] = out[i1], out[i2], out[i3], out[i0]
        else:
            out[i0], out[i1], out[i2], out[i3] = out[i3], out[i0], out[i1], out[i2]
    return out


def invert_word(w: list[int] | tuple[int, ...]) -> list[int]:
    return [-x for x in reversed(w)]


def shift_word(n: int, off: int, w: list[int] | tuple[int, ...]) -> list[int]:
    return [(st if mv > 0 else -st) for mv in w for st in (((abs(mv) - 1 + off) % n) + 1,)]


def step_cut(n: int, cut: int, direction: int, mv: int) -> int:
    ins = (cut - abs(mv) + 1) % n
    if ins < 1 or ins > 3:
        return cut
    if mv > 0:
        return cut + (4 - ins if direction > 0 else -1)
    return cut + (1 if direction > 0 else -ins)


def is_common_cut_191(n: int, b: int, front: list[int], back: list[int], dc: int) -> bool:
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


def verify_chart_191(ch: tuple[list[int], int, list[int], list[int]], req_cuts: list[int] | tuple[int, ...] = ()) -> int:
    sig, e, front, back = ch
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


def dihedral_4(word: str, e: int, front: list[int], back: list[int]):
    n = word_w(word)

    def mir(seq: list[int]) -> list[int]:
        return [(-1 if m > 0 else 1) * (n - abs(m) - 2) for m in seq]

    inv_map = str.maketrans({"B": "C", "C": "B"})
    inv_w = word.translate(inv_map)
    rev_inv = inv_w[::-1]
    rev_w = word[::-1]
    ub = invert_word(back)
    uf = invert_word(front)
    return (
        (word, e, list(front), list(back)),
        (rev_inv, n - e, mir(front), mir(back)),
        (inv_w, n - e, ub, uf),
        (rev_w, e, mir(ub), mir(uf)),
    )


def can_join_strict(left, right) -> bool:
    n, e1 = len(left[0]), left[1]
    h, e2 = len(right[0]), right[1]
    c1 = (n - e1 == 0) or (e2 == 0) or ((n - e1) % 3 == 0) or (e2 % 3 == 0)
    c2 = (h - e2 == 0) or (e1 == 0) or ((h - e2) % 3 == 0) or (e1 % 3 == 0)
    return c1 and c2


def exchange_blocks(start: int, a: int, b: int, size: int) -> list[int]:
    if a == 0 or b == 0:
        return []
    out: list[int] = []
    if b % 3 == 0:
        for off in range(0, b, 3):
            for head in range(a - 1, -1, -1):
                out.append(((start + off + head) % size) + 1)
    elif a % 3 == 0:
        for off in range(a - 3, -1, -3):
            for head in range(b):
                out.append(-(((start + off + head) % size) + 1))
    else:
        raise AssertionError("Block exchange requires 3|a or 3|b")
    return out


def join_two(left, right):
    assert can_join_strict(left, right)
    sig1, e1, f1, b1 = left
    sig2, e2, f2, b2 = right
    n, h = len(sig1), len(sig2)
    size = n + h
    first = list(f1) + shift_word(size, n, f2) + exchange_blocks(e1, n - e1, e2, size)
    second = exchange_blocks(n - e1, h - e2, e1, size) + list(b1) + shift_word(size, n, b2)
    sig = list(sig1) + [n + v for v in sig2]
    return (sig, e1 + e2, first, second)


def embedded_slot(n: int, cuts: list[int], i: int) -> int:
    return i + 3 * sum(1 + (i - d) // n for d in cuts)


def packet_starts_one(n: int, packets: list[tuple[int, int]], cuts: list[int]) -> list[int]:
    starts = [0] * len(cuts)
    for res in sorted({d % n for d in cuts}):
        grp = [j for j, d in enumerate(cuts) if d % n == res]
        grp.sort(key=lambda j: (-cuts[j], packets[j][1], j))
        gsz = len(grp)
        for k, j in enumerate(grp):
            starts[j] = embedded_slot(n, cuts, cuts[j]) - 3 * (gsz - k)
    return starts


def rotate_unwrapped(w: list[int], mv: int) -> None:
    n = len(w)
    i = abs(mv) - 1
    a = [w[(i + k) % n] + ((i + k) // n) * n for k in range(4)]
    res = [a[1], a[2], a[3], a[0]] if mv > 0 else [a[3], a[0], a[1], a[2]]
    for k in range(4):
        j = i + k
        w[j % n] = res[k] - (j // n) * n


def stage_one_interval(n: int, packets: list[tuple[int, int]], before: list[int], after: list[int], mv: int = 0) -> list[int]:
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
    for s, d in zip(p_src, p_dst):
        assign(s, d, 3)

    res: list[int] = []

    def emit(at: int, sign: int) -> None:
        letter = sign * ((at % size) + 1)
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


def insert_many_191(tile, intervals: list[tuple[int, tuple]]):
    non_empty = sorted([(d, ch) for d, ch in intervals if ch[0]], key=lambda x: x[0])
    if not non_empty:
        return tile
    sig, b, front, back = tile
    n = len(sig)
    pieces = []
    packets: list[tuple[int, int]] = []
    extra = added_left = inside_area = inside_len = 0
    for d, inner in non_empty:
        isig, ie, ifront, iback = inner
        h = len(isig)
        assert 0 <= d < n and (not pieces or pieces[-1][0] < d)
        assert h % 3 == 0 and ie % 3 == 0 and 0 <= ie <= h
        assert is_common_cut_191(n, b, front, back, d)
        pieces.append((d, d + extra, inner))
        packets.extend([(d, -1)] * (ie // 3) + [(d, 1)] * ((h - ie) // 3))
        extra += h
        added_left += ie
        inside_area += ie * (h - ie)
        inside_len += len(ifront) + len(iback)

    size = n + extra
    offset = b + added_left
    signs = [sgn for _, sgn in packets]
    cuts = [d for d, _ in packets]
    goals = [d + (b if sgn > 0 else b - n) for d, sgn in packets]

    def advance(word: list[int]) -> list[int]:
        nonlocal cuts
        out: list[int] = []
        for m in word:
            ends = [step_cut(n, cuts[j], signs[j], m) for j in range(len(cuts))]
            for j in range(len(cuts)):
                assert signs[j] * (goals[j] - ends[j]) >= 0
            outside = [ends[j] if signs[j] * m > 0 else cuts[j] for j in range(len(cuts))]
            if cuts != outside:
                out.extend(stage_one_interval(n, packets, cuts, outside))
            out.extend(stage_one_interval(n, packets, outside, ends, m))
            cuts = ends
        return out

    first: list[int] = []
    for _, at, ich in pieces:
        first.extend(shift_word(size, at, ich[2]))
    first.extend(advance(front))
    mid = [max(cuts[j], b) if signs[j] > 0 else min(cuts[j], b) for j in range(len(cuts))]
    if mid != cuts:
        first.extend(stage_one_interval(n, packets, cuts, mid))
        cuts = mid

    second = advance(shift_word(n, b, back))
    if cuts != goals:
        second.extend(stage_one_interval(n, packets, cuts, goals))
    second = shift_word(size, -offset, second)
    for _, at, ich in pieces:
        second.extend(shift_word(size, at, ich[3]))

    old_idx = [i + sum(len(ich[0]) for d, _, ich in pieces if d <= i) for i in range(n)]
    embedded = list(range(size))
    for i in range(n):
        embedded[old_idx[i]] = old_idx[sig[i]]
    for _, at, ich in pieces:
        for j, v in enumerate(ich[0]):
            embedded[at + j] = at + v

    cross_area = offset * (size - offset) - b * (n - b) - inside_area
    assert len(first) + len(second) == len(front) + len(back) + inside_len + cross_area // 3
    res = (embedded, offset, first, second)
    verify_chart_191(res)
    return res


def schedule_1069(n: int, atoms: list[tuple[int, int, int]]) -> list[int]:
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
    word: list[int] = []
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


def compose_circle_191(n: int, b: int, tiles: list[tuple]) -> list[int]:
    assert tiles
    if len(tiles) == 1:
        sig, e, f, bk = tiles[0]
        assert len(sig) == n and e == b
        return list(f) + shift_word(n, b, bk)
    u_all: list[int] = []
    v_all: list[int] = []
    atoms: list[tuple[int, int, int]] = []
    off = 0
    for sig, e, f, bk in tiles:
        nt = len(sig)
        a_i = nt - e
        qa, ra = divmod(a_i, 3)
        u_all.extend(shift_word(n, off, f))
        for j in range(qa):
            atoms.append((off + e + 3 * j, 3, b - e))
        for r in range(ra):
            atoms.append((off + e + 3 * qa + r, 1, b - e))
        v_all.extend(shift_word(n, (off + b) % n, bk))
        off += nt
    assert off == n
    return u_all + schedule_1069(n, atoms) + v_all


# ============================================================================
# Self-Contained Certificate Seed Tables (Identical to C++17 Verifier)
# ============================================================================

MA6_SEEDS_45 = (
    "M 0 0 0 0",
    "AB 3 0 3 3 1 -2 1",
    "BB 3 -1 0 1 -3 3 2",
    "AMB 3 0 3 0 3 -1 3 2",
    "BBM 6 2 0 2 -3 4",
    "BAB 5 0 -3 2 4 3 3 2",
    "BAC 3 -1 -3 1 -3 -3 -4 2",
    "ABB 2 -3 3 3 -2 -3 1 5 -3",
    "ABB 5 0 3 3 -5 3 -5 -1 4 -1",
    "BAB 6 1 3 0 -2 3 1 -4 5",
    "ABMA 3 -1 0 3 1 -4 1 -4 -4",
    "AMAB 2 -2 0 4 4 -2 -3 1",
    "AMAB 6 2 0 1 4 -1 3 2",
    "ABMB 6 1 -3 3 5 1 4 -1 4",
    "ABMC 3 -1 -3 3 1 -4 1 -4 -5",
    "BAMB 3 -2 3 1 1 -5 6 4 -1 -3 -5",
    "BAMB 6 1 3 6 6 1 -2 5 3 -4 3",
    "BAMC 6 2 3 2 -5 -6 3 -2 6 3 1",
    "BAMC 3 -1 3 6 -2 -4 -6 3 1 -2 -4",
    "BBMC 7 2 0 4 -3 5 4 -6 3 2 6",
    "AMAMA 3 0 3 0 -3 5 -3 1 -4 1",
    "BMAMB 9 4 3 2 6 -7 -1 2",
    "ABBMA 8 2 0 4 -8 2 5 -8 3 2 6 -3",
    "ABMAB 8 2 0 4 -2 3 7 6 3 6 2 5",
    "ABMAB 6 0 0 7 -8 5 2 1 4 -7 4 5 8 4",
    "ABMAC 5 0 0 5 6 -2 5 4 3 6 5 -2 -3 -7",
    "ABMBA 6 0 0 2 5 4 5 -2 5 8 7 4 -1 2",
    "ABMCA 5 0 0 7 1 -4 1 -6 -3 -8 -5 -4 -5 8",
    "AMABB 5 -1 0 8 7 5 -1 4 -2 3 -6 3 6 5",
    "AMABB 8 2 0 6 8 4 7 2 5 -6 3 2",
    "AMBAB 5 -1 0 9 4 -1 -3 7 6 -3 2 -4 -5 6",
    "AMBAC 5 0 0 3 -5 -6 3 6 5 4 -7 -1 3 -1",
    "BAMAB 5 -1 0 8 6 5 -3 5 -7 4 1 4 6 -3",
    "BAMAB 8 2 0 5 8 6 3 -7 6 3 2 -4",
    "BAMAC 5 0 0 2 4 3 4 -3 -5 -6 -7 4 2 -8",
    "ABBMB 6 -1 -3 4 -8 5 1 4 -4 -1 6 -4 -5 -7 -8",
    "BMAMAM 6 2 0 3 4 3 -6 -2 -3 -5 7 6",
    "BMAMAM 4 0 0 2 -3 -4 6 4 -2 -3 -5 -7",
    "ABBMAB 9 1 0 6 -5 -6 10 -7 -8 -9 -4 6 9 5 8 -1 -2 5 4",
    "ABBMAC 8 1 0 4 3 -8 -9 6 6 9 5 4 -6 -2 4 -7 -8 -10 3 1",
    "ABBMCC 9 2 -3 13 -11 8 -11 -12 5 8 1 4 7 -9 1 4 7 -4 -5 8 7",
    "AMAMAMAM 6 2 0 8 9 8 7 5 3 2 -4 -6 6 5 -2 5",
    "ABMAMAMAM 6 0 0 4 -8 5 1 4 -7 -4 -1 -8 -5 11 10 -7 10 -12 9 8 6 4",
    "AMBAMAMAM 6 0 0 3 2 -5 -6 -7 -8 -9 6 5 -2 -3 12 -9 6 11 -9 -10 7 5",
    "AMAMAMAMAMAM 9 3 0 15 -4 8 7 1 -4 -5 -10 -13 7 -10 -15 7 -12 6 -9 -7 10 -4 9 13 -1 12 -6 -3 9 8 -10",
)

ODD528_SEEDS_47 = (
    "AB 2 -1 3 1 -2 2 2",
    "AB 3 0 3 3 1 -2 1",
    "BB 3 -1 0 1 -3 3 2",
    "AAB 3 -1 0 3 3 -2 -2 -2",
    "ABA 3 -1 0 3 1 -4 1 4",
    "ABA 4 0 0 0 -1 4 -1 4",
    "BAB 5 0 -3 2 4 3 3 2",
    "BAC 3 -1 -3 1 -3 -3 -4 2",
    "ABB 5 0 3 3 -5 3 -5 -1 4 -1",
    "ABB 6 1 3 4 -2 5 3 -4 2",
    "BAB 3 -2 3 3 -5 2 1 5 4 -1",
    "BAB 6 1 3 0 -2 3 1 -4 5",
    "AAAB 6 1 3 1 4 -1 3 -1 4 -5 6",
    "AAAB 3 -2 3 3 1 -4 1 -4 6 -4 3",
    "AABA 6 1 3 7 -4 5 1 4 -6 1 4",
    "AABB 4 -2 0 2 3 2 5 4 -2 -3 -6 -7",
    "AABB 6 0 0 7 7 -2 -3 5 -6 5 4 -2",
    "ABAB 6 0 0 3 2 -5 -6 -2 5 3 -4 3",
    "ABAC 4 -1 0 2 -5 3 6 5 4 -1 4 -1",
    "ABBA 4 -2 0 5 -3 -4 -6 5 2 6 -3 2",
    "BAAB 6 0 0 6 7 -3 5 -6 5 4 -2 -3",
    "BAAB 3 -3 0 6 6 -1 -4 -5 3 2 -5",
    "BAAB 7 1 0 5 -7 4 3 -6 -7 3 2",
    "BAAC 3 -2 0 3 -5 2 1 -5 -6 4 -1",
    "BABB 5 -2 -3 5 -4 7 -5 -6 3 6 -3 -4 2",
    "BACC 6 1 -3 3 4 3 -6 -3 6 5 -7 4 2",
    "AAAAB 6 0 0 3 2 -5 -6 -3 5 -4 8 6 5 2",
    "AAABA 5 -1 0 6 -2 -4 -6 -7 5 3 6 5 -7 -2",
    "AABAA 6 0 0 4 3 2 -5 -6 4 -2 -3 7 6 -8",
    "AABAA 5 -1 0 3 -7 4 3 -5 -2 7 6 -3 1 6",
    "ABACC 7 1 -6 4 5 2 -8 5 6 9 5 8 -2 5 4 -6",
    "ABABB 10 2 0 4 6 9 5 8 -1 4 -1 7 4 -8",
    "ABBAB 10 2 0 5 1 4 -7 9 8 -1 -4 5 3 8",
    "BAABB 7 -1 0 10 -3 8 -5 -10 -7 -8 6 4 -10 -7 6 5 -2 -3",
    "BBABB 9 0 -3 7 7 6 -9 -10 1 4 7 -4 -1 6 -3 9 6 5",
    "AAAAAB 6 -1 -3 8 -4 9 8 -5 2 7 -5 -6 -5 8 -2 7 -4",
    "AAAABA 9 2 -3 5 2 -5 7 6 -9 -2 -3 6 9 -3 6",
    "AABAAB 9 1 0 4 -9 -10 4 7 -4 -1 6 5 -2 5 -7 4 -8 -5 -9",
    "ABAAAB 9 1 0 3 -9 -10 7 -3 -4 -1 -5 8 6 -5 3 2 -5 -7 -9",
    "ABAAAC 9 2 0 4 2 5 -8 -9 -3 -4 7 6 -4 2 -8 6 5 -9 -10",
    "BAAAAB 9 1 0 3 -9 -10 7 -3 -4 -5 2 -1 8 6 -5 2 -5 -7 -9",
    "BAAAAC 5 -2 0 3 -7 4 3 -7 -4 -8 -5 11 10 -7 -8 6 3 2 11",
    "AABBAB 9 0 -3 8 11 10 2 -5 -6 9 8 7 -4 7 -5 2 -5 2 -6 10 9",
    "ABAAACA 6 -2 -3 8 -9 -12 6 -9 6 5 1 4 -8 -9 12 6 -4 -1 -9 -10 7 -4 -5",
    "AABACAB 9 0 -6 15 -11 13 -2 -3 -5 -7 12 10 9 8 6 4 -11 9 7 8 7 6 -9 12 5 -2",
    "ABAABAB 8 -2 -6 11 -5 2 -12 9 8 -5 -13 8 -10 7 6 9 8 -5 8 -2 -10 7 -4 -11 -12 -5",
    "ABACAAB 9 0 -6 9 5 -8 2 5 13 -11 -12 -8 -9 8 11 -5 8 7 6 -2 5 4 -9 -6 -10 -12",
)

BENCHMARK_CROSS_GAP_SEEDS = (
    "MBAMA 3 0 0 -4 6 -1 -4 -5 3",
    "MAMCAMAMA 9 0 7 3 -6 11 10 -7 -8 -9 -4 7 -1 -4 -5 -8 11 9 7 6 3",
    "AAAAAA 6 0 3 2 -5 -6 6 -3 6 -4 9 8 6 5 2",
    "AAAAAMAM 6 0 3 2 -5 -6 8 -5 -2 -6 -3 11 9 -6 -3 9 -6 -7 -10",
    "AAAAMAMA 8 0 12 11 8 -4 7 -10 1 -4 -5 8 -10 7 6 -4 -1 7 -4",
    "AAMAMA 4 0 4 -5 -6 3 2 6 4 -2 -3",
    "AAMAMA 6 0 4 3 2 -4 -6 -2 -3 6 5",
    "AMCAA 6 -3 4 -5 2 -5 -6 -2 -3 6",
    "MAMAMC 4 0 3 -4 -5 2 6 5 3 -1 -2",
    "MBAAAA 6 0 9 8 5 4 2 1 -6 5 -7 4 -4 -5 8",
    "MBAAAAA 6 -3 7 -8 -10 5 4 -7 1 4 -6 -7 5 10 -7 4 3 -8",
    "MCAAAAA 8 -3 8 8 -3 -4 7 -10 -5 7 6 -4 -1 7 -4 -5 10 8",
)

STAGE1_UNMARKED_SEEDS = (
    "A 1 0",
    "B 2 0",
    "AB 0 3 1 2 2",
    "AB 1 5 1 -2 1 2 1",
    "AB 2 1 -2 2 2",
    "AB 3 2 1 1 -2",
    "AB 4 1 -2 -1 2",
    "AB 5 3 1 2 2",
    "BB 0 0 -3 -1",
    "BB 1 0 1 -3 -2 -3 -2",
    "BB 2 0 -1 3 3 1",
    "BB 3 1 -3 3 2",
    "BB 4 1 3 1",
    "BB 5 4 -3 -2 -3 -2 -3",
    "BB 6 0 -3 -1",
    "BC 0 5 1 -2 1 1 -2 3",
    "BC 1 0 -3 1 3",
    "BC 2 0 2 3 2 3",
    "BC 3 1 -1 -2 -3",
    "AAA 0 4 -3 -2 1 1 2",
    "AAA 1 0 3 3 2 2",
    "AAA 2 5 1 3 -1 3 -1",
    "AAA 3 0 2 -1 -3 -2",
    "AAB 0 3 -4 1 -2 -2",
    "AAB 1 3 -2 1 3 4",
    "AAB 2 1 -2 -3 2 4",
    "AAB 3 3 3 2 2 -2",
    "AAB 4 2 3 2 2 2",
    "AAB 5 1 3 -1 2 2",
    "AAB 6 4 3 2 -3 -4",
    "AAB 7 3 -4 1 -2 -2",
    "ABA 0 1 -2 -3 -1 4",
    "ABA 1 1 3 4 -3 2",
    "ABA 2 1 -2 4 -2 -3",
    "ABA 3 3 1 -4 1 4",
    "ABA 4 0 -1 4 -1 4",
    "ABA 5 6 1 1 3 -4 3 -1",
    "ABA 6 3 -2 -3 4 4",
    "ABA 7 1 -2 -3 -1 4",
    "ABB 0 3 -1 -5 -3 -1 2",
    "ABB 1 1 -5 -2 -5 -2",
    "ABB 2 2 3 -2 5 -3 2",
    "ABB 3 3 4 -2 -3 3 -2 -3",
    "ABB 4 2 1 -4 4 -1 4",
    "ABB 5 3 -5 3 -5 -1 4 -1",
    "ABB 6 3 1 4 -1 -1 3",
    "ABB 7 4 2 5 -4 -2",
    "ABB 8 3 -1 -5 -3 -1 2",
    "ABC 0 3 3 5 2 2 -1",
    "ABC 1 4 1 3 2 -1",
    "ABC 2 4 1 -3 1 3 -4",
    "ABC 3 4 -2 -3 1 -2 -3 -4",
    "ABC 4 2 5 2 -2 4 3",
    "ABC 5 4 -2 3 -5 3 3 1",
    "ABC 6 0 -1 -4 -2 4 3",
    "ABC 7 4 -2 3 5 5",
    "ABC 8 3 3 5 2 2 -1",
    "BAB 0 3 -5 -3 -1",
    "BAB 1 3 1 3 -5 -5 -4 -3",
    "BAB 2 5 -3 2 4 -3 1",
    "BAB 3 3 -5 2 1 5 4 -1",
    "BAB 4 3 4 3 3 -2 -3",
    "BAB 5 2 4 3 3 2",
    "BAB 6 1 5 1 1 3 -1",
    "BAB 7 4 -1 4 1 -5",
    "BAB 8 3 -5 -3 -1",
    "BAC 0 3 3 5 4 -1 -4",
    "BAC 1 4 1 3 -2 1",
    "BAC 2 3 3 -1 -2 -1 -4",
    "BAC 3 1 -3 -3 -4 2",
    "BAC 4 2 3 3 -2 -3 -4",
    "AAAA 0 2 3 4 2 3 -1 5",
    "AAAA 1 6 3 4 5 2 -1 -2 -4",
    "AAAA 2 2 -2 5 5 -2 5 -2",
    "AAAA 3 7 1 2 -5 2 -5 2 1",
    "AAAA 4 3 2 -4 3 -2 -5 -4",
    "BBAACBB 10 15 -6 3 16 13 12 10 8 -6 -7 -9 -11 -14 8 -11 9 9 8 -5 -2 11 -6 -3 14 11 9 8 -5 -6",
    "BBAABCB 10 13 -8 -9 -11 -14 6 -15 3 6 -8 12 -10 -11 9 -8 -8 -5 -6 11 -8 -9 14 12 -2 -3 11 -5 -6 -8",
    "BBAABBC 10 13 -6 13 3 10 -7 -8 -9 6 11 -14 12 -9 -10 9 8 -5 12 -6 11 8 15 14 -2 11 -3 8 -5 -6",
    "BBAABBB 10 13 -8 -9 -12 15 6 -13 -9 -14 3 6 12 -9 -10 -8 -8 -5 -6 11 -8 -9 14 12 -2 -3 -5 -6 11 -8",
    "BABBABB 12 13 13 11 8 5 3 -14 11 8 6 -15 11 9 -12 -5 8 6 -2 -4 7 11 10 8 6 3 14 11",
    "BABACCC 9 10 -8 5 3 -7 -11 -14 -11 -9 6 -9 -8 -5 -2 -9 12 -6 -3 15 11 14 -8 11 10 -5 -12 -7 -8 -10",
    "BABACCB 9 12 -8 -11 -14 -15 5 -8 -11 -12 3 -8 6 -9 10 -7 13 -15 -8 11 10 -13 9 6 4 -2 -3 -5 -7 -8",
    "BABACBC 9 11 -8 5 -11 -12 3 -8 -14 -9 -11 6 -8 -8 -9 11 11 14 13 -16 -5 -6 -2 -3 -8 -5 11 -8 -9 7",
    "BAACCBC 10 11 5 -8 -11 -12 -14 3 -11 -9 6 -9 -10 -7 10 9 -11 14 13 -16 8 6 11 9 5 -2 8 -3 6 5",
    "BAACCBB 12 13 5 -8 -9 -11 -12 3 6 -14 9 9 -11 -15 -12 7 6 5 -9 11 14 10 -2 -3 8 6 -11 5",
    "BAACCBB 10 15 -5 -8 16 -11 14 13 12 10 9 6 3 6 8 -11 8 8 11 8 -5 -2 14 -6 11 9 8 -3 -5 -7",
    "BAACBBC 9 11 -5 -8 -9 -11 6 -14 -11 -9 3 6 -9 10 13 9 8 12 -5 -6 11 9 -14 12 8 -15 -2 -3 -5 -7",
    "BAACBBB 9 19 -5 2 -8 -9 -11 -5 -12 -14 -6 9 2 -7 -8 5 -11 -15 -8 -12 -9 -8 -5 11 -9 14 11 -8 -2 -5",
    "BAABCBC 10 12 7 5 -8 3 13 -10 -11 6 8 -14 -11 8 9 8 12 -5 15 -6 11 14 8 -2 -3 11 -6 9 8 5",
    "BAABCBC 9 13 -5 -12 -12 10 -6 9 3 -14 -6 9 -11 8 7 -9 -9 12 15 11 14 8 -5 11 -2 -6 -3 9 8 -5",
    "BAABCBB 12 14 12 7 5 -8 3 11 -8 6 -9 -10 -14 -11 -15 -12 -5 8 11 -2 -5 8 -5 -3 14 11 8 5",
    "BAABCBB 10 16 -5 -6 3 -8 16 13 12 -9 -10 7 6 11 -14 12 -9 -10 8 11 8 14 11 -5 -6 9 8 -2 -3 -5",
    "BAAAACC 8 8 5 -8 -9 6 3 -12 -9 6 -7 10 9 8 6 -3 -4 2 13 12 -5 -7 -9 -10",
    "BAAAABC 8 9 -9 -10 -12 7 5 3 6 -9 7 9 -6 -7 5 -2 -8 -10 13 12 -3 -5 -7 -9",
    "BAAAABB 9 11 -9 -10 7 -12 5 3 -13 6 -9 -10 7 -6 -3 9 8 6 12 -4 1 -5 -7 -9",
    "AAABBCC 9 11 6 4 -7 -8 -10 -13 2 -10 5 8 8 -7 10 -7 -5 13 -2 -5 -8 -9 12 -15 11 10 7 4",
    "AAABBCB 9 15 -4 -5 -7 -8 -10 -13 -14 9 11 1 6 -9 -10 4 7 -7 10 13 8 8 11 -4 -1 10 7 -4",
    "AAABBCA 11 6 6 8 -13 -11 8 -11 -4 7 -4 -2 10 13 -6 8 7 4 11 10 7 -1 4 2",
    "AAABBCA 9 12 6 4 -7 2 -8 5 -10 14 -12 9 8 9 7 10 -5 -2 8 13 -5 8 11 10 7 4",
    "AAABBCA 8 12 -4 -5 2 -7 -8 -10 -13 -10 9 6 5 -7 -7 10 7 8 7 -5 13 11 10 7 -2 -4",
    "AAABBAA 9 10 6 4 2 -7 -8 5 -11 -12 -8 -9 -5 -6 9 8 -3 7 4 -2 12 11",
    "AAABBAA 7 10 -12 -4 9 -5 8 2 -5 8 6 6 9 8 -5 12 8 -2 11 10 7 -4",
    "AAABAAB 7 11 -11 -4 -12 9 -5 2 -6 8 7 7 5 9 8 -5 -2 8 -10 7 -11 -4",
    "AAABAAA 9 10 6 4 11 -7 2 10 -8 5 -8 -9 -6 -5 -2 8 -5 7 4 11",
    "AAAAABB 9 9 -8 -9 -11 -12 2 6 5 -8 -9 -7 -6 -3 -5 -7 -8 6 4 11 2 -8",
    "BABABB 9 11 -3 -4 -6 -8 -9 -11 7 5 -8 -12 -9 -6 8 11 -5 8 6 -2 -3",
    "BAACCC 7 7 -5 -8 3 5 -11 -8 5 9 8 -5 -2 -6 12 11 -3 9 8 -5 -7",
    "BAACBC 9 7 5 3 -8 -9 6 -11 -8 7 6 -9 11 10 -13 5 -2 -3 8 6 5",
    "BAACBC 7 10 -5 -8 -9 -11 2 6 5 2 -8 5 9 12 8 11 -5 8 -2 -5 -7",
    "BAABCC 9 9 -12 7 5 -8 3 -9 6 -12 -9 -5 -6 9 -2 -3 -6 12 9 8 5",
    "BAABCC 7 8 -5 -6 3 8 -11 9 -6 -7 9 8 12 11 -5 -2 -6 -3 9 8 -5",
    "BAABBC 9 11 -5 -6 3 -8 -9 -11 -12 10 7 6 -8 -5 -6 9 8 -2 12 -3 -5",
    "BAABBB 9 11 -5 -6 3 13 10 9 -6 9 -11 8 7 -5 -6 -2 -3 8 11 8 -5",
    "ABCCBA 10 10 10 8 5 -6 2 5 9 -12 10 8 6 4 9 -2 5 -8 12 9 6 4",
    "ABBCCA 7 9 -5 -6 -9 -12 1 -9 -7 4 -7 9 -7 -7 -4 -1 -5 12 10 9 -6 -7 4",
    "ABBCCA 6 11 1 -4 -6 1 -9 -12 -6 -9 4 4 -6 -8 -10 12 -9 -5 -6 -8 -11 4",
    "ABBCBA 10 10 10 5 8 7 2 5 -13 10 10 8 6 4 -2 5 9 8 -10 13 6 3",
    "ABACBB 9 10 5 -8 -9 6 -11 -12 2 5 -8 -9 -6 8 11 -5 8 6 -2 5 3",
    "ABAACC 6 7 -5 7 -10 2 8 -5 -6 -8 -8 11 10 -5 8 7 -2 -4 -5",
    "ABAACB 9 9 1 7 -10 -11 -4 -4 -5 8 7 -4 -1 7 -4 -5 10 8 7",
    "ABAACA 5 7 -7 1 -4 -10 7 8 -5 -7 -4 -1 10 -7 -8 -4 -5",
    "ABAABC 6 9 -7 -8 5 1 4 1 -10 -7 4 -7 -8 5 -4 -4 11 10 -7",
    "ABAABB 9 9 9 7 -10 5 -11 8 1 4 7 -4 7 -1 10 6 -4 -4 7",
    "ABAABA 9 8 5 2 8 -5 7 6 11 -9 4 -2 7 4 10 3 7",
    "ABAAAB 9 8 5 2 -7 5 10 10 8 8 5 8 -2 5 4 -6 -9",
    "AABCCA 6 9 3 -5 -8 3 2 -5 -12 -9 -6 9 12 8 7 -9 6 5 -2",
    "AABCBA 9 9 4 9 2 -5 8 -11 -5 8 7 6 -3 6 8 11 8 5 2",
    "AABBCA 6 9 -2 -3 8 -5 -11 -7 -8 6 4 -7 -8 11 -9 -9 6 5 -2",
    "AABBBA 9 9 4 2 -5 -6 -9 -9 -11 8 7 6 -3 6 8 11 8 5 2",
    "AABACC 6 8 -2 -3 -5 -7 -10 -7 6 4 -8 10 9 -6 -12 8 7 5 -2",
    "AABACB 6 8 -2 -3 -5 -7 -11 -8 6 4 9 -6 9 11 11 8 7 5 -2",
    "AABABC 9 5 9 7 -10 4 7 -5 7 4 5 -1 -2 -4 -6 -8 11 10 7",
    "AABABB 9 10 8 7 -10 -2 -11 5 -1 4 8 7 -5 7 -2 10 -4 7 6",
    "AABABA 9 5 8 7 -10 4 7 -5 -4 7 -4 -1 -2 -4 10 7 6",
    "AAABCB 9 7 6 4 -7 -10 -11 -8 -8 -4 7 10 -4 -1 -2 -5 8 7 4",
    "AAABBC 6 8 -4 -5 7 -10 8 2 -5 -6 9 8 -5 7 -2 -10 -11 7 -4",
    "AAABBB 9 10 6 4 2 -7 -8 -10 5 -11 8 8 -4 7 -4 -2 10 7 4",
    "AAABBB 6 9 -4 11 -9 -5 -10 7 2 -5 -6 9 8 -5 -2 7 -10 7 -4",
    "AAABBA 9 7 2 -5 -5 -8 -8 -10 7 -3 -4 7 -5 10 7 -4 2",
    "AAABBA 8 9 -4 9 7 5 -10 1 4 7 7 -4 -1 7 -4 -6 10 7",
    "AAABAB 9 7 10 9 6 2 5 -8 -8 -4 -4 -5 3 2 -6 9 8",
    "AAABAB 6 8 -4 -5 -9 2 -10 7 -5 -6 7 -5 -7 -2 9 8 7 -4",
    "AAABAA 6 8 -2 9 6 -3 5 -8 5 4 -5 -6 -2 9 7",
    "AAAABC 8 7 -2 -5 7 6 -9 3 6 -5 -5 -2 7 7 -4 10 9 6",
    "AAAABA 7 7 7 6 4 2 -9 7 5 6 9 -3 6 5 2",
    "AAAABA 6 7 7 -2 -5 -6 3 -9 -6 -5 -7 -2 9 -4 -6",
    "AAAAAB 7 6 4 2 9 -7 -8 5 6 5 -7 -2 5 -8 4",
    "AAAAAB 6 8 -4 9 8 -5 2 7 -5 -6 -5 8 -2 7 -4",
    "AAAAAA 6 3 2 -5 -6 6 -3 6 -4 9 8 6 5 2",
    "BCACB 5 3 -4 -6 3 9 -6 9 8 -10 -11 7 5 -2 -3 -6",
    "BAAAC 6 4 3 -5 -7 4 -4 7 6 -8 5 3 1",
    "BAAAB 9 4 3 -6 8 7 3 2 -4 7",
    "BAAAB 6 5 3 8 -6 -7 4 -4 7 6 5 3 1",
    "AABCA 6 5 4 2 -5 -9 -6 6 9 -3 6 5 2",
    "AABBA 6 4 4 2 -5 -6 6 -3 6 9 8 5 2",
    "AABAA 6 5 8 3 2 -5 -6 4 -2 -3 7 6",
    "AABAA 5 4 -1 -7 4 3 6 5 -2 5 -7 -2",
    "AAABC 6 5 6 4 1 -7 4 -4 -5 8 7 -1 4",
    "AAABB 9 8 1 -3 4 9 7 4 -8 7 -1 4",
    "AAABA 6 5 2 -4 -5 -7 6 -3 -4 7 -4 2",
    "AAABA 5 6 -2 -4 -6 -7 5 3 6 5 -7 -2",
    "AAAAB 6 7 -2 -4 7 -4 3 -5 -6 -3 6 1",
    "AAAAB 5 5 -1 -6 -7 4 3 6 5 -2 5 -2",
    "BACB 6 2 3 -6 -3 -4 7 -5 2 -5 8",
    "BABB 8 3 3 8 6 3 2 -4 6",
    "BABB 6 5 -3 -4 8 -5 -6 -3 -4 6 2",
    "BAAC 4 3 -7 -3 -4 6 -3 -4 2 7",
    "BAAC 3 3 -5 2 1 -5 -6 4 -1",
    "BAAB 7 2 6 5 -1 -2 5 4 -1",
    "BAAB 6 4 -7 4 3 -6 -2 -3 -4 7",
    "ABAC 6 3 1 5 4 -3 5 4 -6 -1",
    "ABAB 6 3 -4 -5 -6 -2 5 4 -1 2",
    "ABAB 4 6 -1 -1 6 -4 -5 3 -4 -5",
    "AABC 6 7 7 4 3 6 2 -4 -5 -2",
    "AABB 7 3 2 7 5 2 2 -3 5",
    "AABB 6 4 3 3 -5 -6 -2 5 -2 1",
    "AABA 6 0 3 -1 3 -4 2 6 6",
    "BCB 6 4 6 5 3 -4 2 2",
    "BBC 6 2 -3 4 -2 -2 5 4",
    "BBB 6 3 -6 3 -6 -2 -2 5",
    "BBCC 6 6 -8 5 5 3 -9 -6 6 9 -3 -4 2 -5",
    "BCBC 6 3 -3 6 4 4 -3 7 -4 2 -5 -6 -8 -9",
    "AAAAABAC 9 9 -3 4 -7 4 -13 10 9 8 7 9 8 7 6 5 12 11 10 9 8 4 -1 7 4 -1 -13 -14 12",
)

STAGE1_BRIDGES = (
    "ACC CA 3 5 3 -2 -9 -6 -3 -8 -5 -9 -2 8",
    "ACC A 3 2 -3 1 7 -4 7 -5 -1",
    "ACB A 6 5 4 4 2 -5 -6 -2 5 -6",
    "ABC A 6 3 -2 3 -6 -2 -3 6 4 4",
    "AC CA 6 3 -2 3 -6 -2 -5 6 4 3",
    "AC BA 6 5 4 4 2 -5 -6 -2 5 -6",
    "AB BA 6 4 -5 2 -4 -6 -2 5 4 -6",
    "AC A 3 2 -4 1 4 -1",
    "AB A 3 3 1 -4 1 4",
    "A CA 3 2 -4 1 4 -1",
    "A BA 3 3 1 -4 1 4",
)


def valid_ma6_subword(w: str) -> bool:
    if len(w) > 12:
        return False
    last_am = ""
    run_b = run_c = am_cnt = 0
    for c in w:
        if c in ("A", "M"):
            if last_am == c:
                return False
            last_am = c
            run_b = run_c = 0
            am_cnt += 1
        elif c == "B":
            if run_c > 0 or run_b >= 2:
                return False
            run_b += 1
        elif c == "C":
            if run_b > 0 or run_c >= 2:
                return False
            run_c += 1
        else:
            return False
    return am_cnt <= 12


def build_verified_bank() -> dict:
    ma6_bank: dict[tuple[str, int], dict] = {}
    odd528_bank: dict[tuple[str, int], dict] = {}
    guarded_all: dict[tuple[str, int], dict] = {}
    stage1_unmarked: dict[tuple[str, int], tuple] = {}
    stage1_pr: dict[tuple[str, int], int] = {}
    bridges = []

    def expand_5col(line: str):
        ps = line.split()
        w, e, de, pr, fsz = ps[0], int(ps[1]), int(ps[2]), int(ps[3]), int(ps[4])
        mvs = [int(x) for x in ps[5:]]
        assert 0 <= fsz <= len(mvs)
        n, qw = word_w(w), word_q(w)
        assert de == e - qw and (e % 3 == 0 or (n - e) % 3 == 0)
        f, b = mvs[:fsz], mvs[fsz:]
        for dw, de_off, df, db in dihedral_4(w, e, f, b):
            ch = (perm_word(dw), de_off, df, db)
            assert verify_chart_191(ch, boundaries(dw)) == pr
            dq = word_q(dw)
            yield {"w": dw, "n": n, "qw": dq, "e": de_off, "de": de_off - dq, "price": pr, "ch": ch}

    for ln in MA6_SEEDS_45:
        for fc in expand_5col(ln):
            k = (fc["w"], fc["e"])
            if valid_ma6_subword(fc["w"]):
                if k not in ma6_bank or fc["price"] < ma6_bank[k]["price"]:
                    ma6_bank[k] = fc
            if k not in guarded_all or fc["price"] < guarded_all[k]["price"]:
                guarded_all[k] = fc

    for ln in ODD528_SEEDS_47:
        for fc in expand_5col(ln):
            k = (fc["w"], fc["e"])
            if k not in odd528_bank or fc["price"] < odd528_bank[k]["price"]:
                odd528_bank[k] = fc
            if k not in guarded_all or fc["price"] < guarded_all[k]["price"]:
                guarded_all[k] = fc
            if k not in stage1_pr or fc["price"] < stage1_pr[k]:
                stage1_unmarked[k] = fc["ch"]
                stage1_pr[k] = fc["price"]

    for ln in BENCHMARK_CROSS_GAP_SEEDS:
        ps = ln.split()
        w, e, pr, fsz = ps[0], int(ps[1]), int(ps[2]), int(ps[3])
        mvs = [int(x) for x in ps[4:]]
        n = word_w(w)
        f, b = mvs[:fsz], mvs[fsz:]
        for dw, de_off, df, db in dihedral_4(w, e, f, b):
            ch = (perm_word(dw), de_off, df, db)
            assert verify_chart_191(ch, boundaries(dw)) == pr
            dq = word_q(dw)
            fc = {"w": dw, "n": n, "qw": dq, "e": de_off, "de": de_off - dq, "price": pr, "ch": ch}
            k = (dw, de_off)
            if k not in guarded_all or pr < guarded_all[k]["price"]:
                guarded_all[k] = fc

    for ln in STAGE1_UNMARKED_SEEDS:
        ps = ln.split()
        w, e, fsz = ps[0], int(ps[1]), int(ps[2])
        mvs = [int(x) for x in ps[3:]]
        f, b = mvs[:fsz], mvs[fsz:]
        for dw, de_off, df, db in dihedral_4(w, e, f, b):
            ch = (perm_word(dw), de_off, df, db)
            dpr = verify_chart_191(ch)
            k = (dw, de_off)
            if k not in stage1_pr or dpr < stage1_pr[k]:
                stage1_unmarked[k] = ch
                stage1_pr[k] = dpr

    for ln in STAGE1_BRIDGES:
        ps = ln.split()
        lw, rw, e, fsz = ps[0], ps[1], int(ps[2]), int(ps[3])
        mvs = [int(x) for x in ps[4:]]
        full = lw + rw
        dc = word_w(lw)
        ch = (perm_word(full), e, mvs[:fsz], mvs[fsz:])
        pr = verify_chart_191(ch, (dc,))
        assert pr <= 0
        bridges.append((full, lw, rw, e, word_q(full), pr, dc, ch))

    return {
        "ma6_bank": ma6_bank,
        "odd528_bank": odd528_bank,
        "guarded_all": guarded_all,
        "stage1_unmarked": stage1_unmarked,
        "bridges": bridges,
    }


def build_pure_triple_neutral_chart(bank: dict, z: str):
    if not z:
        return ([], 0, [], [])
    qz = word_q(z)
    assert set(z) <= {"B", "C"} and qz % 3 == 0
    um = bank["stage1_unmarked"]
    if len(z) >= 3 and z[:3] in ("BBB", "CCC"):
        eh = 6 if z[:3] == "BBB" else 3
        c1 = um[(z[:3], eh)]
        if len(z) == 3:
            return c1
        jt = join_two(c1, build_pure_triple_neutral_chart(bank, z[3:]))
        assert verify_chart_191(jt) <= 0
        return jt
    if z[:2] in ("BC", "CB"):
        c1 = um[(z[:2], 3)]
        if len(z) == 2:
            return c1
        jt = join_two(c1, build_pure_triple_neutral_chart(bank, z[2:]))
        assert verify_chart_191(jt) <= 0
        return jt
    if z[-2:] in ("BC", "CB"):
        c2 = um[(z[-2:], 3)]
        jt = join_two(build_pure_triple_neutral_chart(bank, z[:-2]), c2)
        assert verify_chart_191(jt) <= 0
        return jt
    if (z, qz) in um and verify_chart_191(um[(z, qz)]) <= 0:
        return um[(z, qz)]

    L = len(z)
    dp: list[dict[int, tuple]] = [{} for _ in range(L + 1)]
    dp[0][0] = ([], 0, [], [])
    for i in range(L):
        for ep, chp in dp[i].items():
            prp = 0 if i == 0 else verify_chart_191(chp)
            for ln in range(1, min(7, L - i) + 1):
                sub = z[i : i + ln]
                for es in range(0, 3 * ln + 1, 3):
                    if (sub, es) not in um:
                        continue
                    chs = um[(sub, es)]
                    prs = verify_chart_191(chs)
                    if prp + prs > 3:
                        continue
                    nxt = chs if i == 0 else join_two(chp, chs)
                    et = ep + es
                    if et not in dp[i + ln] or verify_chart_191(nxt) < verify_chart_191(dp[i + ln][et]):
                        dp[i + ln][et] = nxt
    ans = dp[L][qz]
    assert verify_chart_191(ans) <= 0
    return ans


def synthesize_raw_h_chart(bank: dict, word: str):
    if not word:
        return ([], 0, [], [])
    fa, fd = fiber_f(word)
    assert fa in (0, 3) and fd == 0
    if "A" not in word:
        return build_pure_triple_neutral_chart(bank, word)
    cap = 0 if fa == 0 else 3
    qw = word_q(word)
    L = len(word)
    um = bank["stage1_unmarked"]

    sub_ch: list[list[dict[int, tuple[int, tuple]]]] = [[{} for _ in range(L + 1)] for _ in range(L)]

    def put_sub(i: int, j: int, ch) -> None:
        pr = verify_chart_191(ch)
        if pr > 24:
            return
        e = ch[1]
        mp = sub_ch[i][j]
        if e not in mp or pr < mp[e][0]:
            mp[e] = (pr, ch)

    for ln in range(1, min(7, L) + 1):
        for i in range(L - ln + 1):
            j = i + ln
            sub = word[i:j]
            ws = word_w(sub)
            for e in range(ws + 1):
                if (sub, e) in um:
                    put_sub(i, j, um[(sub, e)])
            for k in range(i + 1, j):
                for p1, c1 in sub_ch[i][k].values():
                    if p1 > 18:
                        continue
                    for _, c2 in sub_ch[k][j].values():
                        if can_join_strict(c1, c2):
                            jt = join_two(c1, c2)
                            if verify_chart_191(jt) <= 24:
                                put_sub(i, j, jt)

    seg_3: list[list[dict[int, tuple[int, tuple]]]] = [[{} for _ in range(L + 1)] for _ in range(L)]
    for i in range(L):
        for j in range(i + 1, min(L, i + 7) + 1):
            for e, pair_ec in sub_ch[i][j].items():
                if e % 3 == 0:
                    seg_3[i][j][e] = pair_ec
        for _, lw, rw, _, _, _, dc, bch in bank["bridges"]:
            ll, lr = len(lw), len(rw)
            if i + ll > L or word[i : i + ll] != lw:
                continue
            qmid = 0
            for me in range(i + ll, L - lr + 1):
                if me > i + ll:
                    cm = word[me - 1]
                    if cm not in ("B", "C"):
                        break
                    qmid += LETTER_Q[cm]
                if qmid % 3 == 0 and word[me : me + lr] == rw:
                    j = me + lr
                    z_mid = word[i + ll : me]
                    ch_br = bch if not z_mid else insert_many_191(bch, [(dc, build_pure_triple_neutral_chart(bank, z_mid))])
                    pr = verify_chart_191(ch_br)
                    e = ch_br[1]
                    if e not in seg_3[i][j] or pr < seg_3[i][j][e][0]:
                        seg_3[i][j][e] = (pr, ch_br)

    pref: list[dict[int, tuple[int, tuple]]] = [{} for _ in range(L + 1)]
    pref[0][0] = (0, ([], 0, [], []))
    q_pref = 0
    for i in range(L):
        if i > 0:
            q_pref += LETTER_Q[word[i - 1]]
        for ep, (prp, chp) in pref[i].items():
            if abs(ep - q_pref) > 6:
                continue
            for j in range(i + 1, L + 1):
                for es, (prs, chs) in seg_3[i][j].items():
                    if prp + prs > 48:
                        continue
                    comb = chs if i == 0 else join_two(chp, chs)
                    et = ep + es
                    npr = prp + prs
                    if et not in pref[j] or npr < pref[j][et][0]:
                        pref[j][et] = (npr, comb)

    ans = pref[L][qw][1]
    assert verify_chart_191(ans) <= cap
    return ans


def loop_erase_z6z3(raw: str) -> tuple[str, list[str]]:
    red: list[str] = []
    decs: list[str] = [""]
    states = [(0, 0)]
    first_pos = {(0, 0): 0}
    for ch in raw:
        a, d = states[-1]
        ns = ((a + 1) % 6, d) if ch == "A" else (a, (d + (1 if ch == "B" else 2)) % 3)
        red.append(ch)
        decs.append("")
        states.append(ns)
        if ns in first_pos:
            p = first_pos[ns]
            loop_str = "".join(red[idx] + decs[idx + 1] for idx in range(p, len(red)))
            for idx in range(p + 1, len(states) - 1):
                del first_pos[states[idx]]
            del red[p:]
            del decs[p + 1 :]
            del states[p + 1 :]
            decs[p] += loop_str
        else:
            first_pos[ns] = len(states) - 1

    red_s = "".join(red)
    assert decs[0] + "".join(red_s[i] + decs[i + 1] for i in range(len(red_s))) == raw
    for z in decs:
        if z:
            assert fiber_f(z) == (0, 0)
    return red_s, decs


def try_build_strong_odd_chart(bank: dict, raw: str, max_target_pr: int = -3):
    assert fiber_f(raw) == (3, 0)
    red, decs = loop_erase_z6z3(raw)
    if red == "AAA":
        return None
    L = len(red)
    q_red = word_q(red)
    odd_b = bank["odd528_bank"]

    for co_aligned in (False, True):
        dp: list[dict[int, tuple[int, list]]] = [{} for _ in range(L + 1)]
        dp[0][0] = (0, [])
        for i in range(L):
            for ep, (prp, path) in dp[i].items():
                for ln in range(1, L - i + 1):
                    sub = red[i : i + ln]
                    ws = word_w(sub)
                    for es in range(ws + 1):
                        if not co_aligned and es % 3 != 0:
                            continue
                        if co_aligned and (ws - es) % 3 != 0:
                            continue
                        fc = odd_b.get((sub, es))
                        if fc is None:
                            continue
                        npr = prp + fc["price"]
                        et = ep + es
                        if et not in dp[i + ln] or npr < dp[i + ln][et][0]:
                            dp[i + ln][et] = (npr, path + [(i, ln, fc)])
        if q_red in dp[L] and dp[L][q_red][0] <= max_target_pr:
            pieces = []
            for st_i, ln, fc in dp[L][q_red][1]:
                cuts = boundaries(fc["w"])
                attach = []
                for loc in range(ln):
                    z = decs[st_i + loc]
                    if z:
                        attach.append((cuts[loc], synthesize_raw_h_chart(bank, z)))
                pieces.append(insert_many_191(fc["ch"], attach))
            acc = pieces[0]
            for nxt in pieces[1:]:
                acc = join_two(acc, nxt)
            if decs[L]:
                acc = join_two(acc, synthesize_raw_h_chart(bank, decs[L]))
            assert verify_chart_191(acc) <= max_target_pr
            return acc
    return None


# ============================================================================
# Suite 1: Boundary-State Law & Closed 3+3 Obstruction on MBAMAMAMCAMAMA
# ============================================================================


def find_reduced_word(target: tuple[int, ...], inv: int, memo: dict[tuple[int, ...], bool]) -> bool:
    if inv == 0:
        return True
    if inv % 3 != 0 or len(target) < 4:
        return False
    res = memo.get(target)
    if res is not None:
        return res
    for i in range(len(target) - 3):
        a, b, c, d = target[i], target[i + 1], target[i + 2], target[i + 3]
        if d < a and d < b and d < c:
            prev = target[:i] + (d, a, b, c) + target[i + 4 :]
            if find_reduced_word(prev, inv - 3, memo):
                memo[target] = True
                return True
        if a > b and a > c and a > d:
            prev = target[:i] + (b, c, d, a) + target[i + 4 :]
            if find_reduced_word(prev, inv - 3, memo):
                memo[target] = True
                return True
    memo[target] = False
    return False


_PARETO_CACHE: dict[tuple[int, tuple[int, ...], int], dict[tuple[int, ...], list[tuple[int, tuple[int, ...], tuple[int, ...]]]]] = {}


def exact_all_chart_pareto(w: str, max_side_moves: int, price_cap: int, custom_cuts: list[int] | None = None) -> dict[int, int]:
    n = word_w(w)
    sig = perm_word(w)
    raw_cuts = custom_cuts if custom_cuts is not None else boundaries(w)
    icuts = tuple(c for c in raw_cuts if c > 0)
    kc = len(icuts)
    ckey = (n, icuts, max_side_moves)

    fmap = _PARETO_CACHE.get(ckey)
    if fmap is None:
        def dom(a: tuple[int, tuple[int, ...], tuple[int, ...]], b: tuple[int, tuple[int, ...], tuple[int, ...]]) -> bool:
            if a[0] > b[0] or (a[0] & 1) != (b[0] & 1):
                return False
            for i in range(kc):
                if a[2][i] > b[2][i] or a[1][i] < b[1][i]:
                    return False
            return True

        id_t = tuple(range(n))
        e0 = (0, icuts, icuts)
        fmap = {id_t: [e0]}
        cur_layer = [(list(id_t), e0)]
        for step in range(1, max_side_moves + 1):
            nxt_layer = []
            for p, (_, l_t, r_t) in cur_layer:
                for pos in range(1, n - 2):
                    for sgn in (1, -1):
                        mv = sgn * pos
                        np = list(p)
                        rot_linear_inplace(np, mv)
                        nl = tuple(step_cut(n, l_t[i], -1, mv) for i in range(kc))
                        nr = tuple(step_cut(n, r_t[i], 1, mv) for i in range(kc))
                        nenv = (step, nl, nr)
                        pk = tuple(np)
                        vec = fmap.setdefault(pk, [])
                        if any(dom(old, nenv) for old in vec):
                            continue
                        vec[:] = [old for old in vec if not dom(nenv, old)]
                        vec.append(nenv)
                        nxt_layer.append((np, nenv))
            cur_layer = nxt_layer
        _PARETO_CACHE[ckey] = fmap

    best = {e: 1000 for e in range(n + 1) if e % 3 == 0 or (n - e) % 3 == 0}
    for e in best:
        max_tot = (e * (n - e) + price_cap) // 3
        if max_tot < 0:
            continue
        for pk, fvec in fmap.items():
            if fvec[0][0] > max_tot:
                continue
            aft = [sig[x] for x in pk]
            q = tuple(aft[e:] + aft[:e])
            bvec = fmap.get(q)
            if not bvec or fvec[0][0] + bvec[0][0] > max_tot:
                continue
            for flen, fl, fr in fvec:
                for blen, bl, br in bvec:
                    pr = 3 * (flen + blen) - e * (n - e)
                    if pr >= best[e] or pr > price_cap:
                        continue
                    if all(fr[i] <= e + bl[i] and fl[i] >= e - n + br[i] for i in range(kc)):
                        best[e] = pr
    return best


def exact_1100_min_price(w: str, memos: dict[int, dict]) -> dict[int, int]:
    n = word_w(w)
    best = {e: 1000 for e in range(n + 1) if e % 3 == 0 or (n - e) % 3 == 0}
    if n == 0:
        best[0] = 0
        return best
    sig = perm_word(w)
    if n < 4:
        for e in best:
            if sig[e:] + sig[:e] == list(range(n)):
                best[e] = -e * (n - e)
        return best

    cuts = boundaries(w)
    k = len(w)
    # Precompute per-letter splits with internal inversions of (s, t, sig[t], sig[s]):
    gsplits: list[list[tuple[tuple[int, ...], tuple[int, ...], int, int]]] = []
    for g in range(k):
        st, ln = cuts[g], LETTER_W[w[g]]
        el = list(range(st, st + ln))
        cur_g = []
        for mask in range(1 << ln):
            sp_base = [el[i] for i in range(ln) if (mask >> i) & 1]
            tp_base = [el[i] for i in range(ln) if not ((mask >> i) & 1)]
            for s1 in set(permutations(sp_base)):
                for t1 in set(permutations(tp_base)):
                    u_p = s1 + t1
                    u_y = tuple(sig[x] for x in t1) + tuple(sig[x] for x in s1)
                    dip = sum(1 for a in range(ln) for b in range(a + 1, ln) if u_p[a] > u_p[b])
                    diy = sum(1 for a in range(ln) for b in range(a + 1, ln) if u_y[a] > u_y[b])
                    cur_g.append((s1, t1, dip, diy))
        gsplits.append(cur_g)

    rem = [0] * (k + 1)
    for g in range(k - 1, -1, -1):
        rem[g] = rem[g + 1] + LETTER_W[w[g]]

    memo_n = memos.setdefault(n, {})
    price_lim = 6 if n <= 11 else 3
    for e in list(best.keys()):
        cap_inv = e * (n - e) + price_lim
        # Exact O(k * n) backward-DP lower bound suf_min[g][sl] for remaining (ip + iy):
        inf = 10000
        suf_min = [[inf] * (e + 1) for _ in range(k + 1)]
        suf_min[k][e] = 0
        for g in range(k - 1, -1, -1):
            cg = cuts[g]
            row = suf_min[g]
            nxt_r = suf_min[g + 1]
            for sl in range(max(0, e - rem[g]), min(e, cg) + 1):
                tl = cg - sl
                mv = inf
                for s1, t1, d_ip, d_iy in gsplits[g]:
                    ns = len(s1)
                    if sl + ns <= e:
                        tail = nxt_r[sl + ns]
                        if tail < inf:
                            v = d_ip + d_iy + tl * ns + sl * len(t1) + tail
                            if v < mv:
                                mv = v
                row[sl] = mv

        if suf_min[0][0] > cap_inv:
            continue

        s_acc: list[int] = []
        t_acc: list[int] = []

        def dfs(g: int, ip_cur: int, iy_cur: int) -> None:
            sl, tl = len(s_acc), len(t_acc)
            lim = min(cap_inv, e * (n - e) + best[e] - 1)
            if ip_cur + iy_cur + suf_min[g][sl] > lim:
                return
            if g == k:
                if ip_cur % 3 != 0 or iy_cur % 3 != 0:
                    return
                pr = ip_cur + iy_cur - e * (n - e)
                if pr >= best[e] or pr > price_lim:
                    return
                p = tuple(s_acc + t_acc)
                y = tuple([sig[x] for x in t_acc] + [sig[x] for x in s_acc])
                if find_reduced_word(p, ip_cur, memo_n) and find_reduced_word(y, iy_cur, memo_n):
                    best[e] = pr
                return
            lim = min(cap_inv, e * (n - e) + best[e] - 1)
            for s1, t1, d_ip, d_iy in gsplits[g]:
                ns = len(s1)
                nt = len(t1)
                if sl + ns > e:
                    continue
                nip = ip_cur + d_ip + tl * ns
                niy = iy_cur + d_iy + sl * nt
                if nip + niy + suf_min[g + 1][sl + ns] > lim:
                    continue
                s_acc.extend(s1)
                t_acc.extend(t1)
                dfs(g + 1, nip, niy)
                if ns:
                    del s_acc[-ns:]
                if nt:
                    del t_acc[-nt:]

        dfs(0, 0, 0)
    return best


def run_suite_1(bank: dict) -> None:
    print(
        "[Suite 1] Verifying phase-0 #A-parity law, closed 3+3 split obstruction (+6) &\n"
        "          open cross-seam resolution on (B^{3t+1}A, A, A, C^{3t+1}A, A, A)..."
    )
    for fc in bank["guarded_all"].values():
        assert fc["price"] % 6 == (3 * fc["w"].count("A")) % 6

    bench = "MBAMAMAMCAMAMA"
    L = len(bench)
    dbl = bench + bench
    subwords: set[str] = set()
    splits33: list[tuple[str, str]] = []
    for i in range(L):
        for ln in range(1, L):
            p1, p2 = dbl[i : i + ln], dbl[i + ln : i + L]
            if p1.count("A") == 3 and p2.count("A") == 3:
                splits33.append((p1, p2))
                for p in (p1, p2):
                    for s in range(len(p)):
                        for l2 in range(1, len(p) - s + 1):
                            subwords.add(p[s : s + l2])
    assert len(splits33) == 34 and len(subwords) == 77

    memos: dict[int, dict] = {}
    min_tab: dict[str, dict[int, int]] = {}
    for w in sorted(subwords, key=len):
        min_tab[w] = exact_1100_min_price(w, memos)
        n = word_w(w)
        if 4 <= n <= 9:
            for e, v in exact_all_chart_pareto(w, 3, 6).items():
                min_tab[w][e] = min(min_tab[w][e], v)
        for e in list(min_tab[w].keys()):
            fc = bank["guarded_all"].get((w, e))
            if fc is not None:
                min_tab[w][e] = min(min_tab[w][e], fc["price"])

    # Unconditional check that AMAMA (n=8, tot<=4) and AMAMAM (n=9, tot<=5) have NO chart <= -3:
    for v in exact_all_chart_pareto("AMAMA", 4, 0).values():
        assert v > 0
    for v in exact_all_chart_pareto("AMAMAM", 4, 0).values():
        assert v > 0

    def eval_half(p: str) -> dict[tuple[int, int], int]:
        m = len(p)
        dp: list[dict[tuple[int, int], int]] = [{} for _ in range(m + 1)]
        dp[0][(0, 0)] = 0
        for i in range(m):
            for (de, wf), cur in dp[i].items():
                for l2 in range(1, m - i + 1):
                    sub = p[i : i + l2]
                    q = word_q(sub)
                    for e, pr in min_tab[sub].items():
                        if pr >= 500:
                            continue
                        nk = (de + e - q, wf | (1 if e >= 3 else 0))
                        if nk not in dp[i + l2] or cur + pr < dp[i + l2][nk]:
                            dp[i + l2][nk] = cur + pr
        return dp[m]

    min_33_sum = 1000
    cnt_6 = cnt_inf = 0
    for p1, p2 in splits33:
        d1, d2 = eval_half(p1), eval_half(p2)
        best = min(
            (v1 + v2 for (de1, w1), v1 in d1.items() for (de2, w2), v2 in d2.items() if de1 + de2 == 3 and (w1 | w2) == 1),
            default=1000,
        )
        if best == 1000:
            cnt_inf += 1
        else:
            min_33_sum = min(min_33_sum, best)
            if best == 6:
                cnt_6 += 1
    assert min_33_sum == 6 and cnt_6 == 34 and cnt_inf == 0

    c_mbama = bank["guarded_all"][("MBAMA", 3)]["ch"]
    c_mamcamama = bank["guarded_all"][("MAMCAMAMA", 9)]["ch"]
    turns_by_t = []
    for t in range(4):
        zb, zc = "B" * (3 * t), "C" * (3 * t)
        t1 = c_mbama if not zb else insert_many_191(c_mbama, [(1, build_pure_triple_neutral_chart(bank, zb))])
        t2 = c_mamcamama if not zc else insert_many_191(c_mamcamama, [(4, build_pure_triple_neutral_chart(bank, zc))])
        full = "M" + zb + "B" + "AMAMAM" + zc + "C" + "AMAMA"
        n = word_w(full)
        b = word_q(full) + 3
        moves = compose_circle_191(n, b, [t1, t2])
        assert apply_circ([(x + b) % n for x in perm_word(full)], moves) == list(range(n))
        charge = 3 * len(moves) - b * (n - b)
        assert charge == 0 and len(moves) == b_cap(n) - 1
        turns_by_t.append(len(moves))
    assert turns_by_t == [48, 147, 300, 507]
    print("  Suite 1 PASSED: 34/34 closed 3+3 splits = +6; open 2+4 cross-seam replays = 48, 147, 300, 507 = B_N - 1.")


# ============================================================================
# Suite 2: Complete Closure of All 81,380,209 Twelve-Interval (MA)^6 Circuits
# ============================================================================


def run_suite_2(bank: dict) -> None:
    print(
        "[Suite 2] Verifying 45-orbit (158-chart) (MA)^6 bank across ALL 81,380,209\n"
        "          twelve-interval nonzero-residue circuits..."
    )
    ma6_bank = bank["ma6_bank"]
    assert len(ma6_bank) == 158

    nxt = [[-1, -1, -1, -1]]
    specs: list[list[tuple[int, int, int]]] = [[]]
    single_ok: set[str] = set()
    for fc in ma6_bank.values():
        if fc["de"] == 3 and fc["price"] <= 0:
            single_ok.add(fc["w"])
        if len(fc["w"]) > 11:
            continue
        u = 0
        for ch in fc["w"]:
            cid = CH_ID[ch]
            if nxt[u][cid] == -1:
                nxt[u][cid] = len(nxt)
                nxt.append([-1, -1, -1, -1])
                specs.append([])
            u = nxt[u][cid]
        specs[u].append((fc["de"], fc["price"], 1 if fc["e"] >= 3 else 0))

    has_out = [any(c != -1 for c in row) for row in nxt]

    def check_circle(core: str) -> bool:
        if core in single_ok:
            return True
        L = len(core)

        def check_lin(s: str) -> bool:
            if s in single_ok:
                return True
            dp: list[dict[tuple[int, int], int]] = [{} for _ in range(L + 1)]
            dp[0][(0, 0)] = 0
            for i in range(L):
                if not dp[i]:
                    continue
                u = 0
                for j in range(i, L):
                    u = nxt[u][CH_ID[s[j]]]
                    if u == -1:
                        break
                    for s_de, s_pr, s_w in specs[u]:
                        for (de, f), cur in dp[i].items():
                            if cur > 12:
                                continue
                            nde = de + s_de
                            if -9 <= nde <= 12:
                                nv = max(-12, cur + s_pr)
                                nk = (nde, f | s_w)
                                if nk not in dp[j + 1] or nv < dp[j + 1][nk]:
                                    dp[j + 1][nk] = nv
            return dp[L].get((3, 1), 999) <= 0

        if check_lin(core):
            return True
        for r in range(1, min(L - 1, 10) + 1):
            if check_lin(core[r:] + core[:r]):
                return True
        return False

    gaps = ("", "B", "BB", "C", "CC")
    gdel = (0, 1, 2, 2, 1)
    half_skel = "MAMAMA"

    def step_str(st: list[tuple[int, int, int, int]], pc: str) -> list[tuple[int, int, int, int]]:
        cur = {(u, de, f): pr for u, de, f, pr in st}
        for ch in pc:
            cid = CH_ID[ch]
            nd: dict[tuple[int, int, int], int] = {}
            for (u, de, f), pr in cur.items():
                v = nxt[u][cid]
                if v == -1:
                    continue
                for s_de, s_pr, s_w in specs[v]:
                    nde = de + s_de
                    if -9 <= nde <= 12:
                        npr = max(-12, pr + s_pr)
                        if npr <= 12:
                            k0 = (0, nde, f | s_w)
                            if k0 not in nd or npr < nd[k0]:
                                nd[k0] = npr
                if has_out[v]:
                    kv = (v, de, f)
                    if kv not in nd or pr < nd[kv]:
                        nd[kv] = pr
            cur = nd
            if not cur:
                break
        return [(u, de, f, pr) for (u, de, f), pr in cur.items()]

    half_strs: list[str] = []
    half_rems: list[int] = []
    pos_in_rem = [-1] * 15625
    idx_by_rem: list[list[int]] = [[], [], []]
    left_states: list[list[tuple[int, int, int, int]]] = []
    active_u_set: set[int] = set()

    def dfs_l(idx: int, rem: int, s: str, st: list[tuple[int, int, int, int]]) -> None:
        if idx == 6:
            hid = len(half_strs)
            half_strs.append(s)
            half_rems.append(rem)
            pos_in_rem[hid] = len(idx_by_rem[rem])
            idx_by_rem[rem].append(hid)
            left_states.append(st)
            for u, _, _, _ in st:
                active_u_set.add(u)
            return
        for v in range(5):
            pc = half_skel[idx] + gaps[v]
            dfs_l(idx + 1, (rem + gdel[v]) % 3, s + pc, step_str(st, pc))

    dfs_l(0, 0, "", [(0, 0, 0, 0)])
    active_u_list = sorted(active_u_set)
    u_to_dense = {u: i for i, u in enumerate(active_u_list)}
    nu = len(active_u_list)
    nstates = nu * 22 * 2 * 9

    def state_id(uid: int, de: int, f: int, pr_idx: int) -> int:
        return ((uid * 22 + (de + 9)) * 2 + f) * 9 + pr_idx

    # Use native Python arbitrary-precision ints (5,209-bit bitmasks!)
    win_mask = [[0] * nstates for _ in range(3)]
    for rr in range(3):
        wm = win_mask[rr]
        r_ids = idx_by_rem[rr]
        for ri, rid in enumerate(r_ids):
            rs = half_strs[rid]
            R = len(rs)
            cids = [CH_ID[c] for c in rs]
            sparse: list[list[tuple[int, int, int]]] = [[] for _ in range(R + 1)]
            sparse[R].append((0, 0, 0))
            for p in range(R - 1, -1, -1):
                best_p: dict[tuple[int, int], int] = {}
                u = 0
                for q in range(p, R):
                    u = nxt[u][cids[q]]
                    if u == -1:
                        break
                    sp_u = specs[u]
                    tail_q = sparse[q + 1]
                    if not sp_u or not tail_q:
                        continue
                    for s_de, s_pr, s_w in sp_u:
                        for t_de, t_f, t_val in tail_q:
                            nd = t_de + s_de
                            if -10 <= nd <= 13:
                                nv = max(-15, s_pr + t_val)
                                if nv <= 15:
                                    nk = (nd, t_f | s_w)
                                    if nk not in best_p or nv < best_p[nk]:
                                        best_p[nk] = nv
                sparse[p] = [(d, f, val) for (d, f), val in best_p.items()]

            bit = 1 << ri

            def record_exact(uid: int, r_de: int, r_f: int, r_pr: int) -> None:
                de_l = 3 - r_de
                if de_l < -9 or de_l > 12:
                    return
                top = min(12, -r_pr)
                if top < -12:
                    return
                pidx = (top + 12) // 3
                if r_f == 1:
                    wm[state_id(uid, de_l, 0, pidx)] |= bit
                    wm[state_id(uid, de_l, 1, pidx)] |= bit
                else:
                    wm[state_id(uid, de_l, 1, pidx)] |= bit

            if 0 in u_to_dense:
                uid0 = u_to_dense[0]
                for d, f, val in sparse[0]:
                    record_exact(uid0, d, f, val)

            for uid, u_st in enumerate(active_u_list):
                if u_st == 0:
                    continue
                u = u_st
                best_r: dict[tuple[int, int], int] = {}
                for q in range(R):
                    u = nxt[u][cids[q]]
                    if u == -1:
                        break
                    sp_u = specs[u]
                    tail_q = sparse[q + 1]
                    if not sp_u or not tail_q:
                        continue
                    for s_de, s_pr, s_w in sp_u:
                        for t_de, t_f, t_val in tail_q:
                            nd = t_de + s_de
                            if -10 <= nd <= 13:
                                nv = max(-15, s_pr + t_val)
                                if nv <= 15:
                                    nk = (nd, t_f | s_w)
                                    if nk not in best_r or nv < best_r[nk]:
                                        best_r[nk] = nv
                for (d, f), val in best_r.items():
                    record_exact(uid, d, f, val)

        for uid in range(nu):
            for de_l in range(-9, 13):
                for f_l in (0, 1):
                    base = ((uid * 22 + (de_l + 9)) * 2 + f_l) * 9
                    for pidx in range(7, -1, -1):
                        wm[base + pidx] |= wm[base + pidx + 1]

    solved_all = [0] * 15625
    for lid in range(15625):
        wm = win_mask[(3 - half_rems[lid]) % 3]
        s = 0
        for u, de, f, pr in left_states[lid]:
            if (pr + 12) % 3 == 0:
                s |= wm[state_id(u_to_dense[u], de, f, (pr + 12) // 3)]
        solved_all[lid] = s
    if "MAMAMAMAMAMA" in single_ok:
        solved_all[0] |= 1

    # Precompute base-5 6-tuples for instant rotation index lookup:
    digits6 = []
    for x in range(15625):
        tmp = x
        digs = [0] * 6
        for k in range(5, -1, -1):
            digs[k] = tmp % 5
            tmp //= 5
        digits6.append(tuple(digs))

    all_ones = [(1 << len(idx_by_rem[rr])) - 1 for rr in range(3)]
    direct_u0 = via_rot = via_cc = 0
    for lid in range(15625):
        rr = (3 - half_rems[lid]) % 3
        r_ids = idx_by_rem[rr]
        nr = len(r_ids)
        miss = all_ones[rr] ^ (solved_all[lid] & all_ones[rr])
        if not miss:
            direct_u0 += nr
            continue
        direct_u0 += nr - miss.bit_count()
        dl = digits6[lid]
        while miss:
            lsb = miss & -miss
            miss ^= lsb
            ri = lsb.bit_length() - 1
            rid = r_ids[ri]
            g = dl + digits6[rid]
            rot_ok = False
            for sh in (2, 4, 6, 8, 10):
                nlid = ((((g[sh] * 5 + g[sh + 1]) * 5 + g[(sh + 2) % 12]) * 5 + g[(sh + 3) % 12]) * 5 + g[(sh + 4) % 12]) * 5 + g[(sh + 5) % 12]
                nrid = ((((g[(sh + 6) % 12] * 5 + g[(sh + 7) % 12]) * 5 + g[(sh + 8) % 12]) * 5 + g[(sh + 9) % 12]) * 5 + g[(sh + 10) % 12]) * 5 + g[(sh + 11) % 12]
                if (solved_all[nlid] >> pos_in_rem[nrid]) & 1:
                    rot_ok = True
                    break
            if rot_ok:
                via_rot += 1
            else:
                assert check_circle(half_strs[lid] + half_strs[rid])
                via_cc += 1

    assert direct_u0 + via_rot + via_cc == 81380209
    print(
        f"  Suite 2 PASSED: 81,380,209 / 81,380,209 (100%) (MA)^6 cores verified at charge <= 0\n"
        f"    (direct u_0=0: {direct_u0}, mark-rotations: {via_rot}, wrap-DP: {via_cc})."
    )


# ============================================================================
# Suite 3: 9-State H-Coset Quotient, AAA@3 Two-Cut Obstruction, & 529 Odd Paths
# ============================================================================


def run_suite_3(bank: dict) -> None:
    print(
        "[Suite 3] Verifying 9-state (Z_6 x Z_3)/H quotient (249 paths), AAA@3 two-cut\n"
        "          obstruction (V >= +15), & 528/528 non-AAA simple odd F=(3,0) paths..."
    )
    odd_b = bank["odd528_bank"]
    assert len(odd_b) == 160

    coset_paths: list[str] = []

    def gen9(a3: int, d3: int, cur: str, vis: frozenset[tuple[int, int]]) -> None:
        coset_paths.append(cur)
        for ch, ns in (("A", ((a3 + 1) % 3, d3)), ("B", (a3, (d3 + 1) % 3)), ("C", (a3, (d3 + 2) % 3))):
            if ns not in vis:
                gen9(ns[0], ns[1], cur + ch, vis | {ns})

    gen9(0, 0, "", frozenset({(0, 0)}))
    assert len(coset_paths) == 249
    assert max(len(x) for x in coset_paths) == 8
    assert max(x.count("A") for x in coset_paths) == 6
    assert max(word_w(x) for x in coset_paths) == 22

    assert exact_all_chart_pareto("AAA", 6, 9, [0, 2])[3] == 3
    assert exact_all_chart_pareto("AAA", 6, 9, [0, 4])[3] == 3
    assert exact_all_chart_pareto("AAA", 6, 9, [0, 2, 4])[3] == 1000

    odd529: list[str] = []

    def gen18(a: int, d: int, cur: str, vis: frozenset[tuple[int, int]]) -> None:
        if (a, d) == (3, 0):
            odd529.append(cur)
            return
        for ch, ns in (("A", ((a + 1) % 6, d)), ("B", (a, (d + 1) % 3)), ("C", (a, (d + 2) % 3))):
            if ns not in vis:
                gen18(ns[0], ns[1], cur + ch, vis | {ns})

    gen18(0, 0, "", frozenset({(0, 0)}))
    assert len(odd529) == 529

    by_w3: dict[str, list[tuple[int, int]]] = defaultdict(list)
    by_wd: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for fc in odd_b.values():
        if fc["e"] % 3 == 0:
            by_w3[fc["w"]].append((fc["de"], fc["price"]))
        if (fc["n"] - fc["e"]) % 3 == 0:
            by_wd[fc["w"]].append((fc["de"], fc["price"]))

    def best_lin(y: str, mp: dict[str, list[tuple[int, int]]]) -> int:
        L = len(y)
        dp: list[dict[int, int]] = [{} for _ in range(L + 1)]
        dp[0][0] = 0
        for i in range(L):
            for d, cur in dp[i].items():
                if cur > 30:
                    continue
                for l2 in range(1, L - i + 1):
                    for de, pr in mp.get(y[i : i + l2], ()):
                        nd = d + de
                        if -12 <= nd <= 12:
                            nv = max(-15, cur + pr)
                            if nd not in dp[i + l2] or nv < dp[i + l2][nd]:
                                dp[i + l2][nd] = nv
        return dp[L].get(0, 1000)

    ok_528 = strong_460 = 0
    for y in odd529:
        if y == "AAA":
            continue
        v = min(best_lin(y, by_w3), best_lin(y, by_wd))
        if v <= 3:
            ok_528 += 1
        if v <= -3:
            strong_460 += 1
    assert ok_528 == 528 and strong_460 == 460
    print(
        "  Suite 3 PASSED: 249 H-coset paths (max #A=6, w=22); AAA@3 {0,2,4} >= +15;\n"
        "    528/528 non-AAA odd paths guarded at V <= +3 (460 strong at V <= -3)."
    )


# ============================================================================
# Suite 4: Weak+Weak Obstruction & Local 2-Swap / Cross-Gap Parity Absorption
# ============================================================================


def run_suite_4(bank: dict) -> None:
    print(
        "[Suite 4] Verifying 18 zero-price 2-swap residue absorption tiles & (k, m) >= (0, 0)\n"
        "          weak+weak benchmark family M B A^{3k+1} M A M A M C A^{3m+1} M A M A..."
    )
    two_swap_18 = (
        ("AAB", 3), ("ABA", 3), ("BAA", 3), ("AAC", 4), ("ACA", 4), ("CAA", 4),
        ("AABB", 4), ("ABAB", 6), ("ABBA", 4), ("BAAB", 3), ("BABA", 6), ("BBAA", 4),
        ("AACC", 6), ("ACAC", 4), ("ACCA", 6), ("CAAC", 3), ("CACA", 4), ("CCAA", 6),
    )
    for w, e in two_swap_18:
        fc = bank["odd528_bank"][(w, e)]
        assert fc["price"] == 0 and verify_chart_191(fc["ch"], boundaries(w)) == 0

    assert b_cap(36) == 109 and (18 * 18 + 6) // 3 == 110 and (18 * 18 + 0) // 3 == 108

    c_a6 = bank["guarded_all"][("AAAAAA", 6)]["ch"]
    c_aaa3 = bank["stage1_unmarked"][("AAA", 3)]
    assert verify_chart_191(c_a6) == 0 and verify_chart_191(c_aaa3) == 3

    def make_a6_pow(pairs: int):
        acc = ([], 0, [], [])
        for i in range(pairs):
            acc = c_a6 if i == 0 else join_two(acc, c_a6)
        return acc

    def solve_km(k: int, m: int) -> tuple[int, int]:
        full = "MB" + ("A" * (3 * k + 1)) + "MAMAMC" + ("A" * (3 * m + 1)) + "MAMA"
        n = word_w(full)
        b = word_q(full) + 3
        na = 3 * (k + m) + 6
        allowance = 0 if na % 2 == 0 else 3
        ga = bank["guarded_all"]

        if k == 0 or m == 0:
            t1 = ga[("MBAMA", 3)]["ch"]
            t2 = ga[("MAMCAMAMA", 9)]["ch"]
            if k > 0:
                ins = make_a6_pow(k // 2)
                if k % 2 == 1:
                    ins = c_aaa3 if not ins[0] else join_two(ins, c_aaa3)
                t1 = insert_many_191(t1, [(4, ins)])
            if m > 0:
                ins = make_a6_pow(m // 2)
                if m % 2 == 1:
                    ins = c_aaa3 if not ins[0] else join_two(ins, c_aaa3)
                t2 = insert_many_191(t2, [(7, ins)])
            tiles = [t1, t2]
        elif k % 2 == 1 and m % 2 == 1:
            t1 = ga[("MBAAAA", 6)]["ch"]
            t2 = ga[("MAMAMC", 4)]["ch"]
            t3 = ga[("AAAAMAMA", 8)]["ch"]
            if k > 1:
                t1 = insert_many_191(t1, [(4, make_a6_pow((k - 1) // 2))])
            if m > 1:
                t3 = insert_many_191(t3, [(0, make_a6_pow((m - 1) // 2))])
            tiles = [t1, t2, t3]
        elif k % 2 == 0 and m % 2 == 0:
            t1 = ga[("MBAAAAA", 6)]["ch"]
            t2 = ga[("AAMAMA", 4)]["ch"]
            t3 = ga[("MCAAAAA", 8)]["ch"]
            t4 = ga[("AAMAMA", 6)]["ch"]
            if k > 2:
                t1 = insert_many_191(t1, [(4, make_a6_pow((k - 2) // 2))])
            if m > 2:
                t3 = insert_many_191(t3, [(4, make_a6_pow((m - 2) // 2))])
            tiles = [t1, t2, t3, t4]
        elif k % 2 == 0 and m % 2 == 1:
            t0 = ga[("M", 0)]["ch"]
            t1 = bank["odd528_bank"][("BAA", 3)]["ch"]
            t2 = ga[("AAAAAMAM", 6)]["ch"]
            t3 = ga[("AMCAA", 6)]["ch"]
            t4 = ga[("AAMAMA", 6)]["ch"]
            if k > 2:
                t2 = insert_many_191(t2, [(0, make_a6_pow((k - 2) // 2))])
            if m > 1:
                t4 = insert_many_191(t4, [(0, make_a6_pow((m - 1) // 2))])
            tiles = [t0, t1, t2, t3, t4]
        else:
            t1 = ga[("MBAAAA", 6)]["ch"]
            t2 = ga[("MAMAMC", 4)]["ch"]
            t3 = ga[("AAAAMAMA", 8)]["ch"]
            if k > 1:
                t1 = insert_many_191(t1, [(4, make_a6_pow((k - 1) // 2))])
            ins_m = make_a6_pow((m - 2) // 2)
            ins_m = c_aaa3 if not ins_m[0] else join_two(ins_m, c_aaa3)
            t3 = insert_many_191(t3, [(0, ins_m)])
            tiles = [t1, t2, t3]

        moves = compose_circle_191(n, b, tiles)
        assert apply_circ([(x + b) % n for x in perm_word(full)], moves) == list(range(n))
        charge = 3 * len(moves) - b * (n - b)
        assert charge <= allowance and len(moves) <= b_cap(n)
        return len(moves), charge

    assert solve_km(1, 1) == (108, 0)
    for k, m in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 1), (1, 2), (2, 2), (3, 2), (3, 3), (4, 4)):
        solve_km(k, m)
    print(
        "  Suite 4 PASSED: 18/18 2-swap residue tiles at V=0; (k,m)=(1,1) achieves 108 <= 109 = B_36\n"
        "    (charge 0, beating black-box 110); all 10 (k,m) test boards physically sorted on S_N."
    )


# ============================================================================
# Suite 5: Two-Stage (121) + (1096) Six-Swap Absorption & Physical S_N Replays
# ============================================================================


def find_ma6_route(bank: dict, core: str) -> tuple[int, list[dict]]:
    ma6 = bank["ma6_bank"]
    L = len(core)
    by_word: dict[str, list[dict]] = defaultdict(list)
    for fc in ma6.values():
        by_word[fc["w"]].append(fc)

    for origin in range(L):
        s = core[origin:] + core[:origin]
        fc_single = ma6.get((s, word_q(s) + 3))
        if fc_single is not None and fc_single["price"] <= 0:
            return origin, [fc_single]

        dp: list[dict[tuple[int, int], tuple[int, list[dict]]]] = [{} for _ in range(L + 1)]
        dp[0][(0, 0)] = (0, [])
        for i in range(L):
            for (de, wf), (cur_pr, path) in dp[i].items():
                if cur_pr > 12:
                    continue
                for ln in range(1, min(11, L - i) + 1):
                    for fc in by_word.get(s[i : i + ln], ()):
                        nde = de + fc["de"]
                        npr = cur_pr + fc["price"]
                        if -9 <= nde <= 12 and npr <= 12:
                            nk = (nde, wf | (1 if fc["e"] >= 3 else 0))
                            if nk not in dp[i + ln] or npr < dp[i + ln][nk][0]:
                                dp[i + ln][nk] = (npr, path + [fc])
        if (3, 1) in dp[L] and dp[L][(3, 1)][0] <= 0:
            return origin, dp[L][(3, 1)][1]
    raise AssertionError(f"No route for {core}")


def verify_six_swap_absorption_board(
    bank: dict,
    core: str,
    even_decorations: dict[int, str],
    paired_odd_absorptions: list[tuple[int, str, int, str]],
) -> None:
    L = len(core)
    origin, route = find_ma6_route(bank, core)
    charts_at_cut: dict[int, list[tuple]] = defaultdict(list)
    words_at_cut: dict[int, str] = defaultdict(str)

    for pos, z in even_decorations.items():
        if z:
            assert fiber_f(z) == (0, 0)
            charts_at_cut[pos % L].append(synthesize_raw_h_chart(bank, z))
            words_at_cut[pos % L] += z

    for c1, y1, c2, y2 in paired_odd_absorptions:
        ch1 = try_build_strong_odd_chart(bank, y1, -3)
        assert ch1 is not None
        ch2 = synthesize_raw_h_chart(bank, y2)
        assert verify_chart_191(ch1) <= -3 and verify_chart_191(ch2) <= 3
        charts_at_cut[c1 % L].append(ch1)
        words_at_cut[c1 % L] += y1
        charts_at_cut[c2 % L].append(ch2)
        words_at_cut[c2 % L] += y2

    merged_cut = {}
    for pos, vec in charts_at_cut.items():
        acc = vec[0]
        for nxt in vec[1:]:
            acc = join_two(acc, nxt)
        merged_cut[pos] = acc

    cursor = origin
    inflated_tiles = []
    for fc in route:
        cuts = boundaries(fc["w"])
        attach = []
        for loc in range(len(fc["w"])):
            gpos = (cursor + loc) % L
            if gpos in merged_cut:
                attach.append((cuts[loc], merged_cut[gpos]))
        inflated_tiles.append(insert_many_191(fc["ch"], attach))
        cursor += len(fc["w"])

    full = "".join(words_at_cut.get(i, "") + core[i] for i in range(L))
    n = word_w(full)
    b = word_q(full) + 3
    shift = sum(word_w(words_at_cut.get(i, "")) + LETTER_W[core[i]] for i in range(origin))
    moves = shift_word(n, shift, compose_circle_191(n, b, inflated_tiles))
    assert apply_circ([(x + b) % n for x in perm_word(full)], moves) == list(range(n))
    charge = 3 * len(moves) - b * (n - b)
    assert full.count("A") % 2 == 0 and charge <= 0 and len(moves) <= b_cap(n)


def run_suite_5(bank: dict) -> None:
    print("[Suite 5] Running two-stage (121)+(1096) six-swap absorption & end-to-end S_N replays...")

    def build_core12(g: list[str] | tuple[str, ...]) -> str:
        assert len(g) == 12
        d = sum((1 if c == "B" else 2) for gi in g for c in gi) % 3
        assert d == 0
        return "".join(("M" if i % 2 == 0 else "A") + g[i] for i in range(12))

    explicit_cores = [
        build_core12(("B", "", "B", "", "B", "", "", "", "", "", "", "")),
        build_core12(("", "", "", "B", "", "C", "", "", "", "B", "", "C")),
        build_core12(("", "", "B", "B", "", "", "", "C", "", "C", "", "")),
        build_core12(("", "", "", "BB", "", "BB", "CC", "", "CC", "", "", "")),
        build_core12(("B", "C", "B", "C", "B", "C", "", "", "", "", "", "")),
        build_core12(("B", "B", "B", "C", "C", "C", "BB", "CC", "", "", "", "")),
        build_core12(("B", "C", "BB", "CC", "B", "C", "BB", "CC", "B", "C", "", "")),
        build_core12(("B", "C", "BB", "CC", "B", "C", "BB", "CC", "B", "C", "BB", "CC")),
    ]

    strong_pool: list[str] = []

    def gen_s(a: int, d: int, cur: str, vis: frozenset[tuple[int, int]]) -> None:
        if len(strong_pool) >= 25:
            return
        if (a, d) == (3, 0):
            if try_build_strong_odd_chart(bank, cur, -3) is not None:
                strong_pool.append(cur)
            return
        for ch, ns in (("A", ((a + 1) % 6, d)), ("B", (a, (d + 1) % 3)), ("C", (a, (d + 2) % 3))):
            if ns not in vis:
                gen_s(ns[0], ns[1], cur + ch, vis | {ns})

    gen_s(0, 0, "", frozenset({(0, 0)}))
    assert len(strong_pool) == 25

    def make_decorated_strong(s_base: str, z: str, pref_pos: int) -> str:
        for shift in range(len(s_base) + 1):
            p = (pref_pos + shift) % (len(s_base) + 1)
            cand = s_base[:p] + z + s_base[p:]
            if try_build_strong_odd_chart(bank, cand, -3) is not None:
                return cand
        return z + s_base

    replay_cnt = 0
    for core in explicit_cores:
        verify_six_swap_absorption_board(bank, core, {0: "BC", 3: "BBB", 7: "CBBC"}, [])
        replay_cnt += 1
        y1_b = make_decorated_strong(strong_pool[0], "BC", 2)
        verify_six_swap_absorption_board(bank, core, {1: "BC"}, [(2, y1_b, 9, "ABCABBBA")])
        replay_cnt += 1
        y1_c1 = make_decorated_strong(strong_pool[3], "CB", 2)
        y1_c2 = make_decorated_strong(strong_pool[7], "BBB", 1)
        verify_six_swap_absorption_board(
            bank,
            core,
            {0: "CCC"},
            [(2, y1_c1, 5, "AAAAAAAABCA"), (8, y1_c2, 11, "BCACBABBBA")],
        )
        replay_cnt += 1

    gaps = ("", "B", "BB", "C", "CC")
    gdel = (0, 1, 2, 2, 1)
    raw_weak_pool = ("AAA", "AABCA", "ABCACBA", "ABBBACCCA", "BCABCBCABBBACB", "AAABBB", "AAACCC")
    even_pool = ("", "BC", "CB", "BBB", "CCC", "BCBC", "AAAAAA")

    rng = random.Random(2026120123)
    for _ in range(100):
        g = [""] * 12
        rem = nz = 0
        for i in range(11):
            v = rng.randrange(5)
            g[i] = gaps[v]
            rem = (rem + gdel[v]) % 3
            if v != 0:
                nz += 1
        if nz < 3:
            g[0] = g[1] = g[2] = "B"
            rem = sum(gdel[gaps.index(x)] for x in g[:11]) % 3
        need = (3 - rem) % 3
        cands = [v for v in range(5) if gdel[v] == need]
        g[11] = gaps[rng.choice(cands)]

        core = build_core12(g)
        L = len(core)
        edecs: dict[int, str] = defaultdict(str)
        for _ in range(3):
            edecs[rng.randrange(L)] += rng.choice(even_pool)

        ngroups = rng.choice((1, 2))
        pairs = []
        for _ in range(ngroups):
            s_base = rng.choice(strong_pool)
            ins_at = rng.randrange(len(s_base) + 1)
            y1 = make_decorated_strong(s_base, rng.choice(even_pool), ins_at)
            y2 = rng.choice(raw_weak_pool)
            pairs.append((rng.randrange(L), y1, rng.randrange(L), y2))

        verify_six_swap_absorption_board(bank, core, edecs, pairs)
        replay_cnt += 1

    print(
        f"  Suite 5 PASSED: {replay_cnt} multi-residue 6/12/18-swap physical S_N boards\n"
        f"    (3..12 nonzero intervals + two-cut A Z_1 A Z_2 A absorptions) sorted within B_N."
    )


def main() -> None:
    t0 = time.time()
    print("=" * 80)
    print("AGY-23 Verifier (Python): Open Boundary States, (MA)^6 Closure & 6-Swap Absorption")
    print("=" * 80)
    bank = build_verified_bank()
    print(
        f"[Init] Verified {len(bank['ma6_bank'])} (MA)^6 charts (45 orbits), "
        f"{len(bank['odd528_bank'])} odd-factor/2-swap charts (47 orbits),\n"
        f"       {len(bank['guarded_all'])} total guarded charts, and "
        f"{len(bank['bridges'])} Stage-1 bridges."
    )
    run_suite_1(bank)
    run_suite_2(bank)
    run_suite_3(bank)
    run_suite_4(bank)
    run_suite_5(bank)
    print("=" * 80)
    print(f"ALL 5 SUITES PASSED PERFECTLY in {time.time() - t0:.2f}s.")
    print("=" * 80)


if __name__ == "__main__":
    main()
