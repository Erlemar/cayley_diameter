#!/usr/bin/env python3
"""Standalone stdlib-only Python verifier for AGY-21: The Balanced Mixed Six-Mark Lemma.

Domain: Cyclic words sigma over {A = 10, B = 120, C = 201, M = 0} with #M = 6
  (adjacent marks allowed), #A >= 1, #B = #C = k >= 1, and both band sizes
  divisible by three (b = q(sigma) + 3, a = N - b, 3 | a, 3 | b, so
  a = b = #A + 3k + 3, 3 | #A, N = 2a === 0 (mod 6), N >= 18).

Original parent allowance: 3*B_N - a*b = 3 identically. By 4-cycle sign parity
  and 9 | a*b, 3*J - a*b === 3*#A (mod 6):
  * Even #A (#A = 6r >= 6): required physical charge 3*J - a*b <= 0  (J <= B_N - 1);
  * Odd  #A (#A = 6r + 3):  required physical charge 3*J - a*b <= +3 (J <= B_N).

Run:
  python3 -B -W error verify_balanced_mixed_six_mark.py
  python3 -B -W error verify_balanced_mixed_six_mark.py --full-dominance
"""

from collections import deque
from itertools import permutations
import random
import sys
import time

# ============================================================================
# Core Combinatorial & Wrapped 4-Cycle Primitives
# ============================================================================

LETTER_W = {"A": 2, "B": 3, "C": 3, "M": 1}
LETTER_Q = {"A": 1, "B": 2, "C": 1, "M": 0}


def b_cap(n: int) -> int:
    return (n * n + 15) // 12


def toll_192(l: int, r: int) -> int:
    if not l or not r:
        return 0
    if l == 1 and r == 1:
        return 14
    res = (l * r) % 3
    return 2 * res + (6 if (min(l, r) == 1 and res != 0) else 0)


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


def rot_linear_inplace(p: list[int], mv: int) -> None:
    n = len(p)
    s = abs(mv) - 1
    assert 0 <= s and s + 4 <= n
    if mv > 0:
        p[s], p[s + 1], p[s + 2], p[s + 3] = p[s + 1], p[s + 2], p[s + 3], p[s]
    else:
        p[s], p[s + 1], p[s + 2], p[s + 3] = p[s + 3], p[s], p[s + 1], p[s + 2]


def apply_circ(board: list[int], mvs: list[int]) -> list[int]:
    p = list(board)
    n = len(p)
    for mv in mvs:
        s = (abs(mv) - 1) % n
        i0, i1, i2, i3 = s, (s + 1) % n, (s + 2) % n, (s + 3) % n
        if mv > 0:
            p[i0], p[i1], p[i2], p[i3] = p[i1], p[i2], p[i3], p[i0]
        else:
            p[i0], p[i1], p[i2], p[i3] = p[i3], p[i0], p[i1], p[i2]
    return p


def invert_word(w: list[int] | tuple[int, ...]) -> list[int]:
    return [-m for m in reversed(w)]


def shift_word(n: int, off: int, w: list[int] | tuple[int, ...]) -> list[int]:
    out: list[int] = []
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
# Two-Part (191) Charts, Protected Cuts, Composition, and Packet Inflation
# ============================================================================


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


def verify_chart_191(ch: tuple[list[int], int, list[int], list[int]], req_cuts: tuple[int, ...] = ()) -> int:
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
    n = sum(LETTER_W[c] for c in word)
    mir = lambda seq: [(-1 if m > 0 else 1) * (n - abs(m) - 2) for m in seq]
    inv_w = "".join("C" if c == "B" else "B" if c == "C" else c for c in word)
    ub, uf = invert_word(back), invert_word(front)
    return (
        (word, e, list(front), list(back)),
        (inv_w[::-1], n - e, mir(front), mir(back)),
        (inv_w, n - e, ub, uf),
        (word[::-1], e, mir(ub), mir(uf)),
    )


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
        raise AssertionError("Unaligned exchange_blocks")
    return out


def can_join_strict(left, right) -> bool:
    n, e1 = len(left[0]), left[1]
    h, e2 = len(right[0]), right[1]
    c1 = (n - e1 == 0) or (e2 == 0) or ((n - e1) % 3 == 0) or (e2 % 3 == 0)
    c2 = (h - e2 == 0) or (e1 == 0) or ((h - e2) % 3 == 0) or (e1 % 3 == 0)
    return c1 and c2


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


def stage_one_interval(
    n: int, packets: list[tuple[int, int]], before: list[int], after: list[int], mv: int = 0
) -> list[int]:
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
            if mv > 0:
                tgt += 3 if k == 0 else -1
            else:
                tgt += -3 if k == 3 else 1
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


def insert_one_191(tile, dc: int, inner, new_word: str):
    if not inner[0]:
        return tile
    sig_t, b, tf, tb = tile
    sig_i, e_i, inf_f, inf_b = inner
    n, h = len(sig_t), len(sig_i)
    assert h % 3 == 0 and e_i % 3 == 0 and is_common_cut_191(n, b, tf, tb, dc)
    packets = [(dc, -1)] * (e_i // 3) + [(dc, 1)] * ((h - e_i) // 3)
    size, offset = n + h, b + e_i
    signs = [s for _, s in packets]
    cuts = [d for d, _ in packets]
    goals = [d + (b if s > 0 else b - n) for d, s in packets]

    def advance(word: list[int]) -> list[int]:
        nonlocal cuts
        out: list[int] = []
        for m in word:
            ends = [step_cut(n, cuts[j], signs[j], m) for j in range(len(cuts))]
            outside = [ends[j] if signs[j] * m > 0 else cuts[j] for j in range(len(cuts))]
            if cuts != outside:
                out.extend(stage_one_interval(n, packets, cuts, outside))
            out.extend(stage_one_interval(n, packets, outside, ends, m))
            cuts = ends
        return out

    first = shift_word(size, dc, inf_f) + advance(tf)
    mid = [max(cuts[j], b) if signs[j] > 0 else min(cuts[j], b) for j in range(len(cuts))]
    if mid != cuts:
        first.extend(stage_one_interval(n, packets, cuts, mid))
        cuts = mid
    second = advance(shift_word(n, b, tb))
    if cuts != goals:
        second.extend(stage_one_interval(n, packets, cuts, goals))
    second = shift_word(size, -offset, second) + shift_word(size, dc, inf_b)
    res = (perm_word(new_word), offset, first, second)
    verify_chart_191(res)
    return res


# ============================================================================
# Generalized (1079) Bridges, Two-Cut Boundary Rule & Circular Scheduler
# ============================================================================


def chart191_to_tile1079(ch):
    sig, e, front, back = ch
    n = len(sig)
    assert (n - e) % 3 == 0
    k = (n - e) // 3
    return (n, list(front), [e + 3 * j for j in range(k)], [3 * j for j in range(k)], list(back))


def verify_tile_1079(sig: list[int], tile) -> int:
    n, U, xs, ys, undo_V = tile
    assert len(sig) == n and len(xs) == len(ys)
    k = len(xs)
    for j in range(k):
        assert 0 <= xs[j] and xs[j] + 3 <= n
        assert 0 <= ys[j] and ys[j] + 3 <= n
        if j + 1 < k:
            assert xs[j] + 3 <= xs[j + 1] and ys[j] + 3 <= ys[j + 1]
    p = list(range(n))
    q = list(range(n))
    for mv in U:
        assert 1 <= abs(mv) <= n - 3
        rot_linear_inplace(p, mv)
    for mv in invert_word(undo_V):
        assert 1 <= abs(mv) <= n - 3
        rot_linear_inplace(q, mv)
    aft = [sig[x] for x in p]
    pos_q = [0] * n
    for i, v in enumerate(q):
        pos_q[v] = i
    rx = [False] * n
    ry = [False] * n
    for j in range(k):
        for t in range(3):
            rx[xs[j] + t] = True
            ry[ys[j] + t] = True
            assert pos_q[aft[xs[j] + t]] == ys[j] + t
    assert [aft[i] for i in range(n) if not rx[i]] == [q[i] for i in range(n) if not ry[i]]
    return 3 * (len(U) + len(undo_V)) + 3 * sum(ys[j] - xs[j] for j in range(k))


def trace_cut_1079(tile, dc: int) -> dict:
    n, U, xs, ys, undo_V = tile
    if dc < 0 or dc > n:
        return {"valid": False}
    la = ra = dc
    for mv in U:
        la = step_cut(n, la, -1, mv)
        ra = step_cut(n, ra, 1, mv)
    lc = rc = dc
    for mv in invert_word(undo_V):
        lc = step_cut(n, lc, -1, mv)
        rc = step_cut(n, rc, 1, mv)
    if not (0 <= la <= dc <= ra <= n) or not (0 <= lc <= dc <= rc <= n):
        return {"valid": False}
    for x in xs:
        if (x < la < x + 3) or (x < ra < x + 3):
            return {"valid": False}
    for y in ys:
        if (y < lc < y + 3) or (y < rc < y + 3):
            return {"valid": False}
    rx = [False] * n
    ry = [False] * n
    for x in xs:
        rx[x : x + 3] = [True] * 3
    for y in ys:
        ry[y : y + 3] = [True] * 3
    l_aft = sum(1 for i in range(la) if not rx[i])
    l_q = sum(1 for i in range(rc) if not ry[i])
    if l_aft != l_q:
        return {"valid": False}
    px = sum(1 for x in xs if x < ra)
    py = sum(1 for y in ys if y < lc)
    if px != py:
        return {"valid": False}
    return {
        "valid": True,
        "la": la, "ra": ra, "lc": lc, "rc": rc,
        "l_left": l_aft, "k_left": px, "k_open": len(xs) - px,
    }


def is_common_cut_1079(tile, dc: int) -> bool:
    return trace_cut_1079(tile, dc)["valid"]


def insert_one_1079(tile, dc: int, inner):
    n, U, xs, ys, undo_V = tile
    sig_i, e_z, inf_f, inf_b = inner
    h = len(sig_i)
    a_z = h - e_z
    assert h % 3 == 0 and e_z % 3 == 0 and is_common_cut_1079(tile, dc)
    V_fwd = invert_word(undo_V)

    packets_u = [(dc, -1)] * (e_z // 3) + [(dc, 1)] * (a_z // 3)
    cuts_u = [dc] * len(packets_u)
    U_new = shift_word(n + h, dc, inf_f)
    for m in U:
        ends = [step_cut(n, cuts_u[j], packets_u[j][1], m) for j in range(len(cuts_u))]
        outside = [ends[j] if packets_u[j][1] * m > 0 else cuts_u[j] for j in range(len(cuts_u))]
        if cuts_u != outside:
            U_new.extend(stage_one_interval(n, packets_u, cuts_u, outside))
        U_new.extend(stage_one_interval(n, packets_u, outside, ends, m))
        cuts_u = ends
    la = dc if e_z == 0 else cuts_u[0]
    ra = dc if a_z == 0 else cuts_u[-1]

    packets_v = [(dc, -1)] * (a_z // 3) + [(dc, 1)] * (e_z // 3)
    cuts_v = [dc] * len(packets_v)
    V_new = shift_word(n + h, dc, invert_word(inf_b))
    for m in V_fwd:
        ends = [step_cut(n, cuts_v[j], packets_v[j][1], m) for j in range(len(cuts_v))]
        outside = [ends[j] if packets_v[j][1] * m > 0 else cuts_v[j] for j in range(len(cuts_v))]
        if cuts_v != outside:
            V_new.extend(stage_one_interval(n, packets_v, cuts_v, outside))
        V_new.extend(stage_one_interval(n, packets_v, outside, ends, m))
        cuts_v = ends
    lc = dc if a_z == 0 else cuts_v[0]
    rc = dc if e_z == 0 else cuts_v[-1]

    xs_all = sorted([x + (e_z if x >= la else 0) + (a_z if x >= ra else 0) for x in xs]
                    + [ra + e_z + 3 * j for j in range(a_z // 3)])
    ys_all = sorted([y + (a_z if y >= lc else 0) + (e_z if y >= rc else 0) for y in ys]
                    + [lc + 3 * j for j in range(a_z // 3)])
    return (n + h, U_new, xs_all, ys_all, invert_word(V_new))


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


def compose_circle_universal(n: int, b: int, items: list[tuple[str, object]]) -> list[int]:
    U_all: list[int] = []
    V_all: list[int] = []
    atoms: list[tuple[int, int, int]] = []
    off = 0
    for kind, obj in items:
        if kind == "1079":
            nt, U, xs, ys, undo_V = obj  # type: ignore[misc]
            U_all.extend(shift_word(n, off, U))
            for x, y in zip(xs, ys):
                atoms.append((off + x, 3, b + y - x))
            V_all.extend(shift_word(n, (off + b) % n, undo_V))
            off += nt
        else:
            sig, e, f, bk = obj  # type: ignore[misc]
            nt = len(sig)
            a_i = nt - e
            qa, ra = divmod(a_i, 3)
            U_all.extend(shift_word(n, off, f))
            for j in range(qa):
                atoms.append((off + e + 3 * j, 3, b - e))
            for r in range(ra):
                atoms.append((off + e + 3 * qa + r, 1, b - e))
            V_all.extend(shift_word(n, (off + b) % n, bk))
            off += nt
    assert off == n
    return U_all + schedule_1069(n, atoms) + V_all


# ============================================================================
# Self-Contained Certificate Tables (Identical to C++17 Verifier)
# ============================================================================

UNMARKED_W8_SEEDS = (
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
)

STAGE1_IRREDUCIBLE_SEEDS = (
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

MARKED_SEED_CHARTS = (
    "M 0 0",
    "M 1 0",
    "MMM 0 0",
    "MMM 3 0",
    "MAMA 3 1 -2 -1 -3",
    "MAMAMAMA 6 8 -1 -2 -3 -5 -7 -8 6 4 -4 -5 8 -5",
    "MAAAAAMA 6 13 11 -7 -8 10 -9 -3 -4 6 -9 6 5 1 4 -6 -7 -3",
    "MABCMA 6 3 -8 5 4 -4 -1 -6 -3 8 7 -4 -5 2",
    "MACBMA 6 2 5 5 -4 -1 -5 -2 7 -5 -2 -6 -8 -9",
    "MABBBMA 9 3 6 8 8 -4 -1 -5 -2 -6 -7 -8 5 -2 4 10 -8 -9 -11 -12",
    "MABMA 3 3 -5 3 1 -4 2 -5",
    "MACMA 6 2 5 5 -1 -2 5 -2",
    "BBM 3 1 -3 -2 -3 -4",
    "BBM 4 1 2 -1 4 -1",
    "BBM 6 2 -3 4",
    "CCM 3 1 1 4 -1 -2",
    "CCM 4 0 -1 4 -1 -2",
    "MBBM 4 1 -2 4 -1 -3 -5 4",
    "MAMBC 5 2 3 -5 5 -2 1 -3 -4 -6",
    "MABBBM 8 2 -9 6 -3 -4 7 -4 2 1 -5 -6 -8 -9 -10",
    "MCCCAM 5 2 2 -5 8 7 -4 -1 7 -9 6 5 -2 -3 -10",
    "MACBBM 8 2 5 -8 -3 -4 7 -4 2 1 -5 10 8 -5 8",
    "MCCCA 6 1 -5 -4 -1 -5 -2 -6 -8 9 -7 -8 5 -2 -3",
    "MABBB 6 1 -5 -4 -1 -5 -2 -6 8 7 -9 7 5 -2 5",
    "MAABAA 6 3 4 3 -6 -4 -1 6 9 6 -3 -4 7 8",
    "ACAAMA 6 2 5 4 -4 -1 -5 -6 8 -7 4 -1 -7 -9",
    "MAAAMAAA 6 2 3 -6 8 7 -4 -1 -9 7 -4 7 11 -9 6 5 3 -10",
    "AAMAAAAM 6 2 -7 4 -6 9 8 -5 8 6 3 -1 -2 -4 -5 -10 -7 -11",
    "AMAAAAAM 6 3 -5 -9 -6 -6 -3 -7 -8 6 -3 2 -4 1 11 -8 -5 -9",
    "BBCC 6 6 -8 5 5 3 -9 -6 6 9 -3 -4 2 -5",
    "BCBC 6 3 -3 6 4 4 -3 7 -4 2 -5 -6 -8 -9",
    "MBMBM 6 4 4 1 -5 4 3 6",
    "MBMM 3 0 -1 -3 -3",
    "AAAAMB 6 6 8 -5 2 8 -5 -6 -4 7 -5 2 -5 2",
    "AAAAMB 9 3 4 8 7 -1 4 -1 4 -5 7",
    "AAAMBA 6 6 -5 2 -6 -8 5 6 -4 -5 8 -5 3 2",
    "AMBAMC 3 6 -3 -4 1 -7 -4 1 -7 -4 -8",
    "AMBAMC 6 6 8 -6 3 2 -5 -6 6 5 -2 5 -8 -9",
    "AMBAMC 9 5 2 -5 7 6 -8 2 2 5 8",
    "AMCMMMMA 3 4 -8 -5 2 2 -7 -8 5 5 -2",
    "AMCMMMMA 6 6 8 -5 2 8 -5 -6 6 5 -2 -3 6 8",
    "AMBCAM 3 3 4 -1 -3 9 8 -5 8 -5 -2",
    "AMBCAM 6 3 2 -5 -6 6 9 4 7 -2 -3 6 5 -8",
    "AMBCAM 9 3 7 6 -9 -2 4 3 1 7 6",
    "CAMMMMMA 3 4 -8 -5 3 2 -7 -4 1 -8 -5",
    "CAMMMMMA 6 6 5 3 2 -8 6 5 -4 1 -5 -6 -7 -8",
    "CAMMMMMA 9 5 1 5 4 8 7 -1 -2 5 8",
    "AAMBCM 6 6 7 4 2 -5 -9 -6 6 5 -2 5 3 -7",
    "AMBCMA 3 3 -2 5 -3 8 -6 -7 4 -2 -9",
    "AMBCMA 6 6 -8 -6 3 2 -5 -6 5 5 -2 8 7 5",
    "AMBCMA 9 3 8 -5 7 -2 4 3 -6 8 1",
    "CMAMMMMA 3 4 -8 -5 2 2 -7 -4 -8 -5 3",
    "CMAMMMMA 6 6 6 3 2 -5 -9 -6 6 -3 -4 9 7 5",
    "AMCMAB 3 3 -5 2 2 8 7 -5 -2 -6 -9",
    "AMCMAB 6 6 8 7 -5 2 -5 -6 -4 -5 2 2 -6 -8",
    "AMCMAB 9 3 -6 8 7 -2 4 3 1 7 -4",
    "MABMMMMA 3 4 -8 -5 3 1 -7 -4 2 -8 -5",
    "MABMMMMA 6 6 6 3 1 -8 6 4 -4 2 -5 -6 -7 -8",
    "MABMMMMA 9 5 6 3 -9 6 -9 -2 4 -1 7",
    "AMMABC 6 6 4 -1 7 4 3 -6 -5 -2 -6 8 7 4",
    "AAMAAC 3 4 -3 -7 -4 2 -7 -8 6 -3 1",
    "AAMAAC 6 6 7 5 4 1 -6 4 -4 -1 7 -4 -9 7",
    "MAAMBC 6 6 5 -3 4 1 -7 4 5 -3 8 -5 -6 8",
    "MAAMBC 9 6 5 3 -8 -9 6 -9 -2 4 -1",
    "MMMAAAAM 6 6 7 5 3 2 -4 -6 6 4 4 -1 9 7",
    "AAAMAB 6 6 2 3 8 -6 -7 4 6 5 -2 -7 5 4",
    "AMAMBC 3 4 -7 4 -2 -3 -7 -8 6 5 -2",
    "AMAMBC 6 6 8 5 3 2 -4 -6 6 5 -2 5 -7 -8",
    "AMAMBC 9 5 9 6 5 -7 -8 -2 4 3 1",
    "MMMAMAAA 6 6 8 -5 8 -5 3 -6 -4 -1 -5 -2 8 -5",
    "MAMCMMB 6 6 -5 -3 -7 -8 5 4 -4 -1 7 6 -3",
    "CAAAMMM 6 5 3 2 -5 -9 -6 -4 -6 8 7 5 3",
    "MMMAAAMA 6 6 -3 -5 -7 -8 6 4 -4 -1 -6 8 -5 -2",
    "AAMAAMMM 6 6 7 5 3 2 -4 -6 6 5 -2 -3 9 8",
    "MAMBCA 3 4 5 -2 -4 1 9 -6 9 -6 -3",
    "MAMBCA 6 6 -5 -8 -9 -6 3 -6 -4 -1 -5 -6 4 3",
    "AMBMAC 3 6 4 -7 -1 -3 -4 2 -7 -8 6",
    "AMBMAC 6 6 8 6 -2 -2 5 4 6 5 -2 5 -7 -8",
    "AMBMAC 9 6 9 6 2 5 -7 -8 -2 -2 5",
    "MAAMMMAA 6 6 8 7 -5 2 -5 -6 -4 -1 -5 -2 8 -5",
    "AAMMMMAA 6 6 8 7 -5 2 -5 -6 -4 -5 8 -5 3 2",
    "BCMAAM 3 6 -5 -7 2 1 -4 1 8 -6 9",
    "BCMAAM 6 6 -5 7 -6 -9 3 -6 -5 7 -2 5 4 -2",
    "AAMAMMMA 6 6 8 -5 2 7 -5 -6 -4 -5 8 -5 3 2",
    "BCMMAA 3 4 -6 -3 1 -2 9 -6 -3 9 -6",
    "BCMMAA 6 6 8 -5 8 -5 3 -6 6 5 -2 -3 6 8",
    "BCMMAA 9 5 6 3 -9 6 -9 2 2 -4 6",
    "CMMAAAM 6 6 7 5 3 2 -4 -6 6 -3 -4 9 7",
    "AAMBMC 3 4 -3 -7 -4 2 -7 -8 5 -3 1",
    "AAMBMC 6 6 5 3 2 -6 -7 5 -4 -5 3 1 8 7",
    "AAMBMC 9 4 4 8 -9 7 -1 4 -1 4 7",
    "BMCMAA 3 4 -6 -2 1 -3 9 -6 9 -6 -3",
    "BMCMAA 6 6 -5 -7 -8 4 3 -5 6 5 -7 -9 -2 -3",
    "BMCMAA 9 4 7 3 6 -8 3 2 -5 7 -9",
    "MAAAMMMA 6 6 8 -5 2 7 -5 -6 -4 -1 -5 -2 8 -5",
    "CMAMMAA 3 3 -2 -6 -3 9 -6 -3 9 -6",
    "AAMCMAAAMMMBMA 12 18 -1 3 -20 -16 -17 -18 15 13 -10 12 -14 -6 -7 -8 -9 -10 -11 -12 -10 -11 -12 -13 -14 -7 -8 -9 -10 -11 -4 -5 -6 -7 -8 -2 4 3 -15 -12 -9 -16 -17 -14 -11 20 19 -16 -13 -15",
    "AAMCMAAAMMMMBA 12 18 -1 3 -17 -14 11 -18 -15 -20 -17 14 15 -6 -7 -8 -9 -10 -11 -12 -10 -11 -12 -13 -14 -7 -8 -9 -10 -11 -4 -5 -6 -7 -8 -2 4 3 -15 -12 -9 -16 -17 20 -17 -13 -14 -15 12 11",
    "AAAMBMAAAMCMMM 12 32 -5 -6 4 2 -11 -8 -5 14 -11 -8 -5 14 -16 -11 -8 -12 -9 -13 -10 7 21 20 19 18 17 16 15 14 13 12 11 10 12 15 11 14 -17 -8 11 14 -17 -5 -2 10 9 8 -5 3",
    "AAMBMAAAMMMCMA 12 30 -3 -4 2 15 13 16 -19 -20 11 14 17 16 9 12 15 8 7 6 5 4 11 10 9 8 7 14 13 12 11 10 12 11 10 9 8 7 6 -3 1 14 -12 10 -13 -15 18 17 16 20",
    "AAAAAMMABCMMMM 12 33 -9 -11 13 12 8 7 6 11 10 9 -15 -12 3 6 9 2 5 8 2 5 8 21 20 19 18 17 16 15 14 13 12 11 10 12 15 18 -9 -6 -10 -7 5 -2 13 16 12 15 -10 12",
    "AAAAAMMACBMMMM 12 16 -21 -12 10 -15 -12 -16 -13 2 -5 7 10 6 9 -18 -15 -12 -10 -11 -12 -13 -14 -15 -16 -17 -18 -19 -20 -8 -5 -2 -8 -5 -2 -9 -6 -3 12 15 -9 -10 -11 -6 -7 -8 -12 -13 11 9",
    "AAAAAMMBAMCMMM 12 34 -8 -7 11 10 -16 -13 -14 5 8 11 5 4 8 7 -10 1 4 7 -10 1 4 7 21 20 19 18 17 16 15 14 13 12 11 10 -10 13 16 12 15 11 14 -17 -7 -4 10 13 -8 10",
    "AAAAAMMCAMBMMM 12 29 -10 8 6 5 17 -14 -11 -8 2 5 17 -14 -15 -11 -12 -8 -9 21 20 19 18 17 16 15 14 13 12 11 10 -10 -7 -4 13 16 -11 -8 -5 2 -11 -8 -5 14 13 2 -10 -11 7 8",
    "AAAAAMMMABCMMM 12 31 2 3 1 -2 15 -11 -12 -13 10 7 -16 -13 10 21 20 19 18 17 16 15 14 13 6 5 4 9 8 7 12 11 10 12 11 10 9 8 7 6 5 4 -13 -14 17 16 -10 -7 13 -10",
    "AAAAAMMMACBMMM 12 23 -11 -13 -10 7 -16 -13 -17 -14 11 10 6 9 -19 -20 -16 -17 -13 -14 2 5 8 -11 -11 -11 -8 -5 -2 -11 -8 -5 -2 -12 -9 -6 -3 15 18 21 -12 -9 -6 -13 16 -10 -7 -13 -10 -15",
    "AAAAAMMMBCAMMM 12 27 10 9 8 -11 -12 -2 6 9 -3 -14 5 8 -11 5 8 4 7 19 18 17 16 15 14 13 12 11 10 12 11 15 14 18 17 -8 -9 6 5 5 -2 12 15 11 14 -8 11 -20 -21 -21",
    "AAAAAMMMBMACMM 12 30 2 3 1 -2 -11 -12 9 8 -14 -11 -15 -12 -21 -21 19 18 17 16 15 14 13 6 5 4 9 8 7 12 11 10 12 11 10 9 8 7 6 5 4 15 14 18 17 -11 -8 -12 -9 15",
    "AAAAAMMMCBAMMM 12 28 10 9 8 -11 -14 -4 7 6 5 -8 -11 -15 -12 2 5 10 8 8 19 18 17 16 15 14 13 12 11 10 12 11 15 14 18 17 -8 -5 11 14 -2 -8 -9 7 -4 12 11 -20 -21 -21",
    "AAAAAMMMCMABMM 12 24 10 -13 8 11 -4 6 9 -12 6 9 5 8 -14 -11 2 5 8 18 -17 -14 -11 -17 -14 -11 12 15 18 21 11 14 17 20 -8 -5 -2 11 14 17 10 13 16 9 12 15 8 11 6 -4",
    "AAAAAMMMMBCAMM 12 20 10 13 9 8 7 -10 4 7 13 -10 -11 -19 -15 -12 -16 -13 1 4 7 10 12 11 15 14 18 17 21 20 10 13 16 19 -7 -4 -1 10 13 16 9 12 15 -6 9 12 -7 4 -7 4",
    "AAAAAMMMMCBAMM 12 21 -4 7 -4 7 -12 -9 6 -15 -12 -9 -16 -13 -10 -20 -17 -14 -11 -21 -18 -15 -12 -10 -7 -4 -1 13 16 19 -10 -7 -4 -1 13 16 12 15 19 11 10 -13 -7 -4 10 -7 -8 -9 -13 -10",
    "AAABMMMMAAAMCM 12 23 15 14 -11 -12 -13 -9 6 -9 -10 -1 -17 -14 -11 -18 -15 -12 3 6 9 -21 -18 -15 -12 -11 13 16 19 12 15 18 -8 -5 -2 -9 -6 -3 -10 -7 -4 11 12 -9 -6 -11 -8 15 -12 -9",
    "AAACMMMMAAAMBM 12 25 9 12 -15 8 11 6 9 -12 -11 4 7 10 3 6 9 2 5 8 -18 -15 -12 -19 -16 -13 11 12 15 18 21 -9 -6 -3 12 15 18 11 14 17 1 10 9 -6 9 13 12 11 -14 -15",
    "AAAMAMBMACMMAM 12 31 2 3 1 -2 -7 9 -12 9 8 19 18 -21 -14 -15 -16 -17 -18 -11 -12 -13 -14 -15 6 5 4 9 8 7 12 11 10 12 11 10 9 8 7 6 5 4 -13 -14 -15 -16 -10 -12 -12 19",
    "AAAMAMMBAMCMAM 12 31 2 3 1 -2 -9 -10 21 -19 16 -19 -20 14 13 12 11 17 16 15 14 7 10 13 6 5 4 9 8 7 12 11 10 12 11 10 9 8 7 6 5 4 15 14 13 12 -9 18 16 16",
    "AAAMBMAAAMMMMC 12 29 -5 -6 4 2 -11 -8 -5 14 17 -11 -8 -5 14 17 -19 -11 -8 -12 -9 -13 -10 7 -14 -11 -15 -12 -16 -13 10 12 15 11 14 -17 -8 11 14 -17 20 19 18 -5 -2 10 9 8 -5 3",
    "AAAMBMMMAAAMCM 12 28 -5 2 -6 -11 -8 5 6 -16 18 -21 15 14 13 12 11 10 9 8 7 18 17 16 15 14 13 12 11 10 12 11 10 15 14 13 -7 -4 -8 -5 11 -8 -5 3 2 -9 -10 -17 19 18",
    "AAAMCMAMAMAMBM 12 28 2 3 1 -2 -12 -14 -15 -16 10 13 9 12 -18 -15 -19 -16 7 10 13 6 5 4 9 8 7 12 11 10 12 11 10 9 8 7 6 5 4 15 18 21 14 17 13 16 -18 -10 -11 -13",
    "AABAMMMAACAMMM 12 32 3 -2 -2 -10 -11 -12 9 17 -15 -12 -16 -13 21 20 19 18 17 16 15 14 7 6 5 4 10 9 8 7 13 12 11 10 12 11 10 9 8 7 6 5 -2 -13 -15 17 16 14 12 -9",
    "AABAMMMACAAMMM 12 32 3 -2 -2 18 -10 -11 -12 9 -15 -12 -16 -13 21 20 19 18 17 16 15 14 7 6 5 4 10 9 8 7 13 12 11 10 12 11 10 9 8 7 6 5 -2 -13 -14 17 -14 12 17 -9",
    "AACAMMMABAAMMM 12 28 -17 -12 -9 14 -17 14 -11 -12 -13 10 -19 -16 -13 7 10 6 9 -20 -21 -17 -18 -14 -15 2 5 8 -11 -12 -10 -11 -12 -13 -7 -8 -9 -10 -4 -5 -6 -7 2 2 -3 16 15 -12 -9 -18",
    "AAMMMABAAMMMAC 12 30 -5 -12 9 -6 -7 -8 -4 5 -14 -11 -8 -15 -12 -9 -16 -13 -10 1 4 7 -17 -14 -11 -18 -15 -12 -19 -16 -13 10 -10 -7 -4 -1 13 16 19 12 15 18 -20 11 10 -7 -4 -9 -12 11",
    "BMAAMC 6 6 7 -5 -6 3 -8 -5 -4 -5 2 8 -5 2",
    "AMMMAB 3 5 6 -4 -5 2 2 -5 -2",
    "AMMMAB 4 5 -4 -5 -6 3 2 5 5 -2",
    "BCMMMA 2 4 -1 -4 2 2 8 -6 -7",
    "CMMMAA 4 5 -4 -2 -6 3 3 6 -3 -4",
    "MMMAAMMM 4 4 -7 5 3 2 6 5 3 -1",
    "ABMC 3 3 1 -4 1 -4 -5",
    "BMCMA 4 3 -6 3 3 6 5 -2 -3",
    "MCMAMMA 6 5 -7 4 3 -8 -5 -4 6 5 3 -1",
    "AMMAB 3 5 -1 5 -3 -4 2 -4",
    "AMMAB 6 4 -1 -3 5 4 -2 4",
    "AAMMB 3 5 1 -4 -5 3 1 -4",
    "AAMMB 6 4 -2 -1 5 4 -2 4",
    "BMAMC 4 4 -2 -4 -5 3 6 5 -2",
    "ABCA 4 5 1 -3 1 -7 -4 -4 7 -5",
    "AMCMA 3 5 -1 6 -3 -4 2 5",
    "AMMMBMA 5 5 -7 5 3 2 -4 -4 7 6 -3 -2",
    "ABBA 4 5 -3 -4 -6 5 2 6 -3 2",
    "MACMMMA 6 5 3 1 -6 -7 4 -3 -4 7 -4 -5",
    "ACMMMA 3 5 -6 -4 1 -4 1 -5 -6",
    "ABBMA 3 4 1 -7 -4 1 -6 -7 5 4",
    "AMCCMA 3 3 1 -4 1 9 -6 -3 8 -6 9",
    "AAAAA 3 5 5 -4 1 -4 1 7 -4 7",
    "AAAMB 7 5 -3 1 -3 6 5 -1 -4 5",
    "AAAMMA 4 5 -2 -4 -6 3 4 6 5 -2",
    "AMMBA 3 5 -2 -3 1 -6 -3 6",
    "AMCMMA 4 5 6 5 5 3 2 6 4 -2",
    "AABMA 4 4 3 -6 3 2 6 5 -2",
    "MCMAA 3 1 -3 6 -3 6 -3 -1",
    "AAMAC 4 3 -3 -5 2 6 5 -2 -4",
    "AMBMMC 5 4 -6 3 2 -5 6 5 -2 -8 5",
    "MCMAMA 3 4 -6 3 3 1 -5 -6 4",
    "AAMAMA 4 4 -5 -6 3 2 6 4 -2 -3",
    "MAMMAMAA 3 5 -3 9 -7 -4 1 8 -6 -3 -7",
    "AAMMAA 3 5 -4 1 -7 -4 1 7 -4",
)


def build_verified_bank() -> dict:
    unmarked: dict[tuple[str, int], tuple] = {}
    all_charts: dict[tuple[str, int], tuple] = {}
    unmarked_pr: dict[tuple[str, int], int] = {}
    all_pr: dict[tuple[str, int], int] = {}

    def reg(lines, into_unmarked: bool) -> None:
        for ln in lines:
            parts = ln.split()
            w, e, nf = parts[0], int(parts[1]), int(parts[2])
            mvs = [int(x) for x in parts[3:]]
            f, b = mvs[:nf], mvs[nf:]
            for dw, de, df, db in dihedral_4(w, e, f, b):
                ch = (perm_word(dw), de, df, db)
                pr = verify_chart_191(ch)
                if into_unmarked and ((dw, de) not in unmarked_pr or pr < unmarked_pr[(dw, de)]):
                    unmarked[(dw, de)] = ch
                    unmarked_pr[(dw, de)] = pr
                if (dw, de) not in all_pr or pr < all_pr[(dw, de)]:
                    all_charts[(dw, de)] = ch
                    all_pr[(dw, de)] = pr

    reg(UNMARKED_W8_SEEDS, True)
    reg(STAGE1_IRREDUCIBLE_SEEDS, True)
    reg(MARKED_SEED_CHARTS, False)

    stage1_bridges = []
    for ln in STAGE1_BRIDGES:
        parts = ln.split()
        lw, rw, e, nf = parts[0], parts[1], int(parts[2]), int(parts[3])
        mvs = [int(x) for x in parts[4:]]
        f, b = mvs[:nf], mvs[nf:]
        full = lw + rw
        dc = sum(LETTER_W[c] for c in lw)
        qf = sum(LETTER_Q[c] for c in full)
        ch = (perm_word(full), e, f, b)
        pr = verify_chart_191(ch, (dc,))
        assert pr <= 0
        stage1_bridges.append((full, lw, rw, e, qf, pr, dc, ch))

    t_mabbbma = (15, [-12, 9], [5, 11], [2, 7], invert_word([-5, 2, 7, -5, -10]))
    assert verify_tile_1079(perm_word("MABBBMA"), t_mabbbma) == 0 and is_common_cut_1079(t_mabbbma, 3)

    t_macccma = (15, [-7, -5, 2, -8], [4, 9, 12], [2, 6, 9], invert_word([12, 10, 9, -11]))
    assert verify_tile_1079(perm_word("MACCCMA"), t_macccma) == 0 and is_common_cut_1079(t_macccma, 12)

    t_mabbbam = (15, [2, 8, -11, 8], [4, 10], [2, 7], invert_word([-5]))
    assert verify_tile_1079(perm_word("MABBBAM"), t_mabbbam) == 0 and is_common_cut_1079(t_mabbbam, 12)

    t_aammacamm = (15, [4, 1, -6, 4], [6, 9, 12], [0, 7, 12], invert_word([-4, 1, 8, -10]))
    assert verify_tile_1079(perm_word("AAMMACAMM"), t_aammacamm) == 0

    t_aammabamm = (15, [4, 1, -6, 4], [6, 10], [1, 7], invert_word([-4, -10, 8, -10]))
    assert verify_tile_1079(perm_word("AAMMABAMM"), t_aammabamm) == 0

    return {
        "unmarked": unmarked,
        "all_charts": all_charts,
        "all_pr": all_pr,
        "stage1_bridges": stage1_bridges,
        "bridges_1079": {
            "MABBBMA_9": ("MABBBMA", t_mabbbma),
            "MACCCMA_6": ("MACCCMA", t_macccma),
            "MABBBAM_9": ("MABBBAM", t_mabbbam),
            "AAMMACAMM_6": ("AAMMACAMM", t_aammacamm),
            "AAMMABAMM_9": ("AAMMABAMM", t_aammabamm),
        },
    }


def build_exact_ball(sz: int, max_d: int | None = None) -> dict[tuple[int, ...], int]:
    id_p = tuple(range(sz))
    dist = {id_p: 0}
    q = deque([id_p])
    while q:
        cur = q.popleft()
        d = dist[cur]
        if max_d is not None and d >= max_d:
            continue
        for s in range(sz - 3):
            a = cur[:s] + (cur[s + 1], cur[s + 2], cur[s + 3], cur[s]) + cur[s + 4 :]
            if a not in dist:
                dist[a] = d + 1
                q.append(a)
            b = cur[:s] + (cur[s + 3], cur[s], cur[s + 1], cur[s + 2]) + cur[s + 4 :]
            if b not in dist:
                dist[b] = d + 1
                q.append(b)
    return dist


# ============================================================================
# Constructive Pure-Triple & Unmarked Neutral Chart Builders
# ============================================================================


def build_pure_triple_neutral_chart(bank: dict, z: str):
    if not z:
        return ([], 0, [], [])
    qz = sum(LETTER_Q[c] for c in z)
    assert set(z) <= {"B", "C"} and qz % 3 == 0
    unmarked = bank["unmarked"]
    if len(z) >= 3 and z[:3] in ("BBB", "CCC"):
        eh = 6 if z[:3] == "BBB" else 3
        c1 = unmarked[(z[:3], eh)]
        if len(z) == 3:
            return c1
        jt = join_two(c1, build_pure_triple_neutral_chart(bank, z[3:]))
        assert verify_chart_191(jt) <= 0
        return jt
    if z[:2] in ("BC", "CB"):
        c1 = unmarked[(z[:2], 3)]
        if len(z) == 2:
            return c1
        jt = join_two(c1, build_pure_triple_neutral_chart(bank, z[2:]))
        assert verify_chart_191(jt) <= 0
        return jt
    if z[-2:] in ("BC", "CB"):
        c2 = unmarked[(z[-2:], 3)]
        jt = join_two(build_pure_triple_neutral_chart(bank, z[:-2]), c2)
        assert verify_chart_191(jt) <= 0
        return jt
    if (z, qz) in unmarked and verify_chart_191(unmarked[(z, qz)]) <= 0:
        return unmarked[(z, qz)]
    L = len(z)
    dp: list[dict[int, tuple]] = [{} for _ in range(L + 1)]
    dp[0][0] = ([], 0, [], [])
    for i in range(L):
        for ep, chp in dp[i].items():
            prp = 0 if i == 0 else verify_chart_191(chp)
            for ln in range(1, min(7, L - i) + 1):
                sub = z[i : i + ln]
                for es in range(0, 3 * ln + 1, 3):
                    if (sub, es) not in unmarked:
                        continue
                    chs = unmarked[(sub, es)]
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


def synthesize_stage1_unmarked_chart(bank: dict, word: str):
    if not word:
        return ([], 0, [], [])
    na = word.count("A")
    nb = word.count("B")
    nc = word.count("C")
    assert na + nb + nc == len(word) and na % 3 == 0 and (nb - nc) % 3 == 0
    cap = 0 if na % 6 == 0 else 3
    qw = sum(LETTER_Q[c] for c in word)
    unmarked = bank["unmarked"]
    L = len(word)

    sub_ch = [[{} for _ in range(L + 1)] for _ in range(L)]

    def put_sub(i: int, j: int, ch) -> None:
        pr = verify_chart_191(ch)
        if pr > 24:
            return
        e = ch[1]
        mp = sub_ch[i][j]
        if e not in mp or pr < verify_chart_191(mp[e]):
            mp[e] = ch

    for ln in range(1, min(7, L) + 1):
        for i in range(L - ln + 1):
            j = i + ln
            sub = word[i:j]
            ws = sum(LETTER_W[c] for c in sub)
            for e in range(ws + 1):
                if (sub, e) in unmarked:
                    put_sub(i, j, unmarked[(sub, e)])
            for k in range(i + 1, j):
                for c1 in sub_ch[i][k].values():
                    if verify_chart_191(c1) > 18:
                        continue
                    for c2 in sub_ch[k][j].values():
                        if can_join_strict(c1, c2):
                            jt = join_two(c1, c2)
                            if verify_chart_191(jt) <= 24:
                                put_sub(i, j, jt)

    seg_3 = [[{} for _ in range(L + 1)] for _ in range(L)]
    for i in range(L):
        for j in range(i + 1, min(L, i + 7) + 1):
            for e, ch in sub_ch[i][j].items():
                if e % 3 == 0:
                    seg_3[i][j][e] = ch
        for _, lw, rw, _, _, _, dc, bch in bank["stage1_bridges"]:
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
                    ch_br = bch if not z_mid else insert_one_191(
                        bch, dc, build_pure_triple_neutral_chart(bank, z_mid), word[i:j]
                    )
                    pr = verify_chart_191(ch_br)
                    e = ch_br[1]
                    if e not in seg_3[i][j] or pr < verify_chart_191(seg_3[i][j][e]):
                        seg_3[i][j][e] = ch_br

    pref: list[dict[int, tuple]] = [{} for _ in range(L + 1)]
    pref[0][0] = ([], 0, [], [])
    q_pref = 0
    for i in range(L):
        if i > 0:
            q_pref += LETTER_Q[word[i - 1]]
        for ep, chp in pref[i].items():
            if abs(ep - q_pref) > 6:
                continue
            prp = 0 if i == 0 else verify_chart_191(chp)
            for j in range(i + 1, L + 1):
                for es, chs in seg_3[i][j].items():
                    prs = verify_chart_191(chs)
                    if prp + prs > 48:
                        continue
                    comb = chs if i == 0 else join_two(chp, chs)
                    et = ep + es
                    if et not in pref[j] or verify_chart_191(comb) < verify_chart_191(pref[j][et]):
                        pref[j][et] = comb

    ans = pref[L][qw]
    assert verify_chart_191(ans) <= cap
    return ans


# ============================================================================
# Suites 1..6
# ============================================================================


def run_suite_1(bank: dict) -> None:
    print("[Suite 1] Verifying balanced phase-0 ledger, sign-parity dichotomy, MAAAAAMA(6)=0 & V(AAA,3)=+3...")
    for na in range(1, 31):
        for k in range(1, 16):
            n = 2 * na + 6 * k + 6
            b = na + 3 * k + 3
            a = n - b
            assert a == b
            assert (a % 3 == 0 and b % 3 == 0) == (na % 3 == 0)
            if na % 3 != 0:
                continue
            assert n % 6 == 0 and n >= 18
            assert 3 * b_cap(n) - a * b == 3
            sig = perm_word("M" * 6 + "A" * na + "B" * k + "C" * k)
            brd = [(sig[i] + b) % n for i in range(n)]
            vis = [False] * n
            even_cyc = 0
            for i in range(n):
                if not vis[i]:
                    ln, cur = 0, i
                    while not vis[cur]:
                        vis[cur] = True
                        cur = brd[cur]
                        ln += 1
                    if ln % 2 == 0:
                        even_cyc += 1
            j_mod2 = even_cyc % 2
            assert j_mod2 == (k + 1) % 2
            for J in range(b_cap(n) - 4, b_cap(n) + 3):
                if J % 2 != j_mod2:
                    continue
                assert (3 * J - a * b) % 6 == (3 * na) % 6
                if J <= b_cap(n):
                    if na % 6 == 0:
                        assert 3 * J - a * b <= 0 and J <= b_cap(n) - 1
                    else:
                        assert 3 * J - a * b <= 3 and J <= b_cap(n)

    ch_ma5 = bank["all_charts"][("MAAAAAMA", 6)]
    assert verify_chart_191(ch_ma5, (1, 3, 5, 7, 9, 11, 12)) == 0

    ch_aaa = bank["unmarked"][("AAA", 3)]
    assert verify_chart_191(ch_aaa) == 3
    levels = [{tuple(range(6))}]
    for _ in range(3):
        nxt = set()
        for p in levels[-1]:
            for mv in (1, -1, 2, -2, 3, -3):
                arr = list(p)
                rot_linear_inplace(arr, mv)
                nxt.add(tuple(arr))
        levels.append(nxt)
    sig_aaa = perm_word("AAA")
    for df in range(3):
        for f in levels[df]:
            rot = tuple(sig_aaa[f[(i + 3) % 6]] for i in range(6))
            for db in range(3 - df):
                assert rot not in levels[db]
    for du in range(4):
        for dv in range(4 - du):
            for x0 in range(4):
                for y0 in range(4):
                    if du + dv + y0 - x0 > 0:
                        continue
                    for p in levels[du]:
                        aft = [sig_aaa[p[i]] for i in range(6)]
                        for qn in levels[dv]:
                            if aft[x0 : x0 + 3] == list(qn[y0 : y0 + 3]):
                                la = [aft[i] for i in range(6) if not (x0 <= i < x0 + 3)]
                                lq = [qn[i] for i in range(6) if not (y0 <= i < y0 + 3)]
                                assert la != lq
    print("  Suite 1 PASSED: 3*B_N - a*b = 3, 3*J - a*b === 3*#A (mod 6), V(MAAAAAMA,6) = 0, V(AAA,3) = +3.")


def run_suite_2(bank: dict, d9: dict[tuple[int, ...], int]) -> None:
    print("[Suite 2] Proving forced positive-cost cycles for closed-boundary & fixed-origin state sets...")
    pad9_cache: dict[tuple[int, ...], int] = {}

    def pad9(o: tuple[int, ...]) -> int:
        if o in pad9_cache:
            return pad9_cache[o]
        w = len(o)
        mx = 0
        for j in range(9 - w + 1):
            p = list(range(9))
            for i in range(w):
                p[j + i] = j + o[i]
            v = d9[tuple(p)]
            if v > mx:
                mx = v
        pad9_cache[o] = mx
        return mx

    b9 = build_exact_ball(9, 4)
    b10 = build_exact_ball(10, 4)
    b11 = build_exact_ball(11, 4)

    assert verify_chart_191(bank["unmarked"][("CAB", 3)]) == -3
    assert verify_chart_191(bank["unmarked"][("BAC", 5)]) == -3

    w4 = ("MA" + "B" * 12 + "MA" + "C" * 12) * 3
    o4 = ("MA" + "B" * 12 + "M" + "C" * 12) * 3
    subs = set()
    for big in (w4 + w4, o4 + o4):
        for i in range(len(big) // 2):
            for ln in range(1, 8):
                subs.add(big[i : i + ln])
    assert len(subs) == 102

    V_sub: dict[str, list[int]] = {}
    for s in sorted(subs, key=lambda x: (len(x), x)):
        sig = perm_word(s)
        w = len(sig)
        row = [10000] * (w + 1)
        for e in range(w + 1):
            if (s, e) in bank["all_pr"]:
                row[e] = min(row[e], bank["all_pr"][(s, e)])
        if w <= 8:
            for f in permutations(range(w)):
                fc = pad9(f)
                aft = tuple(sig[f[i]] for i in range(w))
                for e in range(w + 1):
                    v = 3 * (fc + pad9(aft[e:] + aft[:e])) - e * (w - e)
                    if v < row[e]:
                        row[e] = v
        elif w <= 11:
            ball = b9 if w == 9 else (b10 if w == 10 else b11)
            for f, df in ball.items():
                aft = tuple(sig[f[i]] for i in range(w))
                for e in range(w + 1):
                    if (e % 3 != 0 and (w - e) % 3 != 0) or row[e] <= -3:
                        continue
                    rot = aft[e:] + aft[:e]
                    if rot in ball:
                        v = 3 * (df + ball[rot]) - e * (w - e)
                        if v < row[e]:
                            row[e] = v
        for cut in range(1, len(s)):
            if s[:cut] in V_sub and s[cut:] in V_sub:
                r1, r2 = V_sub[s[:cut]], V_sub[s[cut:]]
                u, v = len(r1) - 1, len(r2) - 1
                for e1 in range(u + 1):
                    if r1[e1] >= 5000:
                        continue
                    for e2 in range(v + 1):
                        if r2[e2] >= 5000:
                            continue
                        cand = r1[e1] + r2[e2] + toll_192(u - e1, e2) + toll_192(v - e2, e1)
                        if cand < row[e1 + e2]:
                            row[e1 + e2] = cand
        has_a = "A" in s
        for e in range(w + 1):
            if (e % 3 == 0 or (w - e) % 3 == 0) and row[e] < 5000:
                assert row[e] >= (3 if has_a else 0)
        V_sub[s] = row

    def min_cyclic_phase0(circ: str) -> int:
        L = len(circ)
        b_tgt = 3 + sum(LETTER_Q[c] for c in circ)
        best = 100000
        for rot in range(7):
            s = circ[rot:] + circ[:rot]
            dp = [[100000] * (b_tgt + 1) for _ in range(L + 1)]
            dp[0][0] = 0
            for i in range(L):
                for ln in range(1, min(7, L - i) + 1):
                    row = V_sub[s[i : i + ln]]
                    w = len(row) - 1
                    for e in range(w + 1):
                        if (e % 3 != 0 and (w - e) % 3 != 0) or row[e] >= 5000:
                            continue
                        re = row[e]
                        for u in range(b_tgt - e + 1):
                            if dp[i][u] + re < dp[i + ln][u + e]:
                                dp[i + ln][u + e] = dp[i][u] + re
            best = min(best, dp[L][b_tgt])
        return best

    for k in (3, 4, 5):
        wk = ("MA" + "B" * (3 * k) + "MA" + "C" * (3 * k)) * 3
        ok = ("MA" + "B" * (3 * k) + "M" + "C" * (3 * k)) * 3
        assert min_cyclic_phase0(wk) == 18
        assert min_cyclic_phase0(ok) == 9

    c_b12 = build_pure_triple_neutral_chart(bank, "B" * 12)
    br_mac = insert_one_1079(
        bank["bridges_1079"]["MACCCMA_6"][1], 12, build_pure_triple_neutral_chart(bank, "C" * 9)
    )
    w_rot = ("MA" + "C" * 12 + "MA" + "B" * 12) * 3
    n_rot = sum(LETTER_W[c] for c in w_rot)
    b_rot = 3 + sum(LETTER_Q[c] for c in w_rot)
    mvs = compose_circle_universal(n_rot, b_rot, [("1079", br_mac), ("191", c_b12)] * 3)
    assert 3 * len(mvs) - b_rot * (n_rot - b_rot) == 0
    print("  Suite 2 PASSED: all 102 W_k/O_k L<=7 tiles satisfy V>=+3 (with A) / V>=0 (A-free); closed cycles pay +18 / +9.")


def run_suite_3(bank: dict, d9: dict[tuple[int, ...], int], full_dominance: bool) -> None:
    print("[Suite 3] Proving the Neutral Even-Swap Lemma on {A,B,C}^* (18-fiber dominance + 11,735 minimal loops)...")
    pad9_cache: dict[tuple[int, ...], int] = {}

    def pad9(o: tuple[int, ...]) -> int:
        if o in pad9_cache:
            return pad9_cache[o]
        w = len(o)
        mx = 0
        for j in range(9 - w + 1):
            p = list(range(9))
            for i in range(w):
                p[j + i] = j + o[i]
            v = d9[tuple(p)]
            if v > mx:
                mx = v
        pad9_cache[o] = mx
        return mx

    Win, Radius = 7, 2
    Range = 2 * Radius + 1
    AL = "ABC"
    byL = [[""]]
    for L in range(1, Win + 1):
        byL.append([p + c for p in byL[L - 1] for c in AL])

    V: dict[str, list[int]] = {}
    gram: dict[str, list[tuple[int, int, int, int]]] = {}
    unmarked = bank["unmarked"]
    for L in range(1, Win + 1):
        for s in byL[L]:
            w = sum(LETTER_W[c] for c in s)
            qs = sum(LETTER_Q[c] for c in s)
            row = [10000] * (w + 1)
            al = [10000] * (w + 1)
            for e in range(w + 1):
                if (s, e) in unmarked:
                    row[e] = min(row[e], verify_chart_191(unmarked[(s, e)]))
            if w <= 8:
                sig = perm_word(s)
                for f in permutations(range(w)):
                    fc = pad9(f)
                    aft = tuple(sig[f[i]] for i in range(w))
                    for e in range(w + 1):
                        v = 3 * (fc + pad9(aft[e:] + aft[:e])) - e * (w - e)
                        if v < row[e]:
                            row[e] = v
            for cut in range(1, L):
                r1, r2 = V[s[:cut]], V[s[cut:]]
                u, v = len(r1) - 1, len(r2) - 1
                for j in range(u + 1):
                    rj = r1[j]
                    if rj >= 5000:
                        continue
                    for k in range(v + 1):
                        rk = r2[k]
                        if rk >= 5000:
                            continue
                        sm = rj + rk
                        if j % 3 == 0 and k % 3 == 0 and sm < al[j + k]:
                            al[j + k] = sm
                        cand = sm + toll_192(u - j, k) + toll_192(v - k, j)
                        if cand < row[j + k]:
                            row[j + k] = cand
            rules = []
            for e in range(0, w + 1, 3):
                if abs(e - qs) <= 4 and row[e] < al[e] and row[e] <= 12:
                    rules.append((L, qs, e, row[e]))
            if rules:
                gram[s] = rules
            V[s] = row

    def fib_step(fib: int, ch: str) -> int:
        a6, d3 = divmod(fib, 3)
        if ch == "A":
            a6 = (a6 + 1) % 6
        elif ch == "B":
            d3 = (d3 + 1) % 3
        else:
            d3 = (d3 + 2) % 3
        return 3 * a6 + d3

    # Exact Stage-1 DP evaluator across all 11,735 minimal zero-return loops
    bridges = bank["stage1_bridges"]

    def eval_stage1_dp(w: str) -> int:
        L = len(w)
        qw = sum(LETTER_Q[c] for c in w)
        dp: list[dict[int, int]] = [{} for _ in range(L + 1)]
        dp[0][0] = 0
        for i in range(L):
            for ep, vp in dp[i].items():
                for ln in range(1, min(Win, L - i) + 1):
                    row = V[w[i : i + ln]]
                    for es in range(0, len(row), 3):
                        if row[es] < 5000:
                            et = ep + es
                            if et not in dp[i + ln] or vp + row[es] < dp[i + ln][et]:
                                dp[i + ln][et] = vp + row[es]
                for _, lw, rw, ef, _, pr, _, _ in bridges:
                    ll, lr = len(lw), len(rw)
                    if i + ll > L or w[i : i + ll] != lw:
                        continue
                    qm = 0
                    for me in range(i + ll, L - lr + 1):
                        if me > i + ll:
                            cm = w[me - 1]
                            if cm not in ("B", "C"):
                                break
                            qm += LETTER_Q[cm]
                        if qm % 3 == 0 and w[me : me + lr] == rw:
                            et = ep + ef + qm
                            if et not in dp[me + lr] or vp + pr < dp[me + lr][et]:
                                dp[me + lr][et] = vp + pr
        return dp[L].get(qw, 9999)

    min_loops = 0
    path: list[str] = []

    def dfs_loops(cur_f: int, vis_mask: int) -> None:
        nonlocal min_loops
        for ch in AL:
            nf = fib_step(cur_f, ch)
            path.append(ch)
            if nf == 0:
                min_loops += 1
                assert eval_stage1_dp("".join(path)) <= 0
            elif not (vis_mask & (1 << nf)):
                dfs_loops(nf, vis_mask | (1 << nf))
            path.pop()

    dfs_loops(0, 1)
    assert min_loops == 11735

    # Constructively synthesize and verify explicit unpadded (191) charts on nested witnesses
    for hw in (
        "ABBBBBCAAAABCCCCCA",
        "ACCCCCBAAAACBBBBBA",
        "ABBBBBBBBBCAAAABCCCCCCCCCA",
        "ABBBBCBAAAACBBBBCA",
        "ABBBBCAAAABCCCCA",
        "ABBACCABBACCABBACC",
    ):
        assert verify_chart_191(synthesize_stage1_unmarked_chart(bank, hw)) <= 0

    # 18-fiber adversary dominance automaton (runs m=1..14 fast check by default, full m=1..43 under --full-dominance)
    prefs = {""}
    for s in gram:
        for i in range(1, len(s) + 1):
            prefs.add(s[:i])
    for _, lw, rw, _, _, _, _, _ in bridges:
        for i in range(1, len(lw) + 1):
            prefs.add(lw[:i])
        for i in range(1, len(rw) + 1):
            prefs.add(rw[:i])
    names = sorted(prefs)
    sid = {s: i for i, s in enumerate(names)}
    S = len(names)
    rw_list = ["A", "BA", "CA"]
    rw_id = {"A": 0, "BA": 1, "CA": 2}
    NR, CLags = 3, 2
    CStride = NR * Range * 3
    BaseDim = Range * Win
    TotalDim = BaseDim + CLags * CStride
    Inf = 200

    def fib_of(s: str) -> int:
        f = 0
        for ch in s:
            f = fib_step(f, ch)
        return f

    q_mod3 = lambda fib: ((fib // 3) - (fib % 3)) % 3
    nst = [[0] * 3 for _ in range(S)]
    arcs = [[[] for _ in range(Range)] for _ in range(S)]
    open_trigs = [[] for _ in range(S)]
    close_trigs = [[] for _ in range(S)]
    for i, nm in enumerate(names):
        for ci, ch in enumerate(AL):
            s = nm + ch
            while s not in sid:
                s = s[1:]
            nst[i][ci] = sid[s]
        s = nm
        while s:
            if s in gram:
                for Lr, qv, off, pr in gram[s]:
                    for t in range(-Radius, Radius + 1):
                        pt = t + qv - off
                        if abs(pt) <= Radius:
                            arcs[i][Radius + t].append(((Win - Lr) * Range + Radius + pt, pr))
            s = s[1:]
        for _, lw, rw, ef, qf, pr, _, _ in bridges:
            if nm.endswith(lw):
                delta = ef - qf
                for tt in range(-Radius, Radius + 1):
                    if abs(tt - delta) <= Radius:
                        open_trigs[i].append(((Win - len(lw)) * Range + Radius + tt - delta, rw_id[rw], tt, pr))
        for r, rw in enumerate(rw_list):
            if nm.endswith(rw):
                close_trigs[i].append((len(rw), r))

    needed = [[() for _ in range(18)] for _ in range(S)]
    for i, nm in enumerate(names):
        for fib in range(18):
            req = []
            for k in range(min(Win, len(nm) + 1)):
                s = nm[len(nm) - k :] if k > 0 else ""
                if k > 0 and not any((s + ch) in sid for ch in AL):
                    continue
                sf = fib_of(s)
                pq = q_mod3(3 * (((fib // 3) - (sf // 3)) % 6) + (((fib % 3) - (sf % 3)) % 3))
                for t in range(-Radius, Radius + 1):
                    if (t + pq) % 3 == 0:
                        req.append((Win - 1 - k) * Range + Radius + t)
            nq = q_mod3(fib)
            for lag in range(CLags):
                for r, rw in enumerate(rw_list):
                    if lag >= len(rw) or (lag > 0 and (len(nm) < lag or nm[-lag:] != rw[:lag])):
                        continue
                    qr = sum(LETTER_Q[c] for c in rw[lag:])
                    bc = BaseDim + (CLags - 1 - lag) * CStride + r * (Range * 3)
                    for t in range(-Radius, Radius + 1):
                        for q3 in range(3):
                            if (lag == 0 or q3 == 0) and (t + ((nq - q3 + qr) % 3)) % 3 == 0:
                                req.append(bc + (Radius + t) * 3 + q3)
            needed[i][fib] = tuple(req)

    c_idx = lambda lr, r, ti, q3: BaseDim + lr * CStride + r * (Range * 3) + ti * 3 + q3
    init = [Inf] * TotalDim
    init[(Win - 1) * Range + Radius] = 0
    cur = [[] for _ in range(S * 18)]
    cur[sid[""] * 18 + 0].append(tuple(init))
    history = [cur]
    base_row = (Win - 1) * Range
    horizon = 46 if full_dominance else 12
    dom_pair = None

    for m in range(1, horizon + 1):
        nxt = [[] for _ in range(S * 18)]
        for ix, hlist in enumerate(cur):
            if not hlist:
                continue
            st, fib = divmod(ix, 18)
            for ci, ch in enumerate(AL):
                ts = nst[st][ci]
                nfib = fib_step(fib, ch)
                req = needed[ts][nfib]
                dest = nxt[ts * 18 + nfib]
                nq = q_mod3(nfib)
                dq = 2 if ch == "B" else (1 if ch == "C" else 0)
                for h in hlist:
                    z = list(h[Range:BaseDim]) + [Inf] * Range + list(h[BaseDim + CStride :]) + [Inf] * CStride
                    if dq:
                        b_in = BaseDim + (CLags - 1) * CStride
                        for r_ti in range(NR * Range):
                            off = b_in + r_ti * 3
                            v0, v1, v2 = h[off], h[off + 1], h[off + 2]
                            if dq == 2:
                                if v0 != Inf: z[off + 2] = v0
                                if v1 != Inf: z[off] = v1
                                if v2 != Inf: z[off + 1] = v2
                            else:
                                if v0 != Inf: z[off + 1] = v0
                                if v1 != Inf: z[off + 2] = v1
                                if v2 != Inf: z[off] = v2
                    for t in range(-Radius, Radius + 1):
                        if (t + nq) % 3 == 0:
                            val = Inf
                            for prev, pr in arcs[ts][Radius + t]:
                                hp = h[prev]
                                if hp != Inf and hp + pr < val:
                                    val = hp + pr
                            for lag_rw, r_idx in close_trigs[ts]:
                                cv = h[c_idx((CLags - 1) - (lag_rw - 1), r_idx, Radius + t, 0)]
                                if cv < val:
                                    val = cv
                            z[base_row + Radius + t] = Inf if val > 70 else max(-12, val)
                    for prev_cell, r_idx, tt, pr in open_trigs[ts]:
                        pv = h[prev_cell]
                        if pv != Inf and max(-12, pv + pr) <= 9:
                            ic = c_idx(CLags - 1, r_idx, Radius + tt, 0)
                            cand = max(-12, pv + pr)
                            if cand < z[ic]:
                                z[ic] = cand
                    zt = tuple(z)
                    # Adversary dominance: o dominates zt iff o[k] >= zt[k] on all needed coords
                    if any(all(o[k] >= zt[k] for k in req) for o in dest):
                        continue
                    dest[:] = [o for o in dest if not all(zt[k] >= o[k] for k in req)]
                    dest.append(zt)
        cur = nxt
        history.append(cur)
        me = max((h[base_row + Radius] for st in range(S) for h in cur[st * 18]), default=-999)
        mo = max((h[base_row + Radius] for st in range(S) for h in cur[st * 18 + 9]), default=-999)
        assert me <= 0 and mo <= 3
        if full_dominance and m >= 12:
            prev6 = history[m - 6]
            if all(
                any(all(b[k] >= h[k] for k in needed[ix // 18][ix % 18]) for b in prev6[ix])
                for ix, hlist in enumerate(cur) for h in hlist
            ):
                dom_pair = (m - 6, m)
                break

    if full_dominance:
        assert dom_pair is not None and dom_pair[1] == dom_pair[0] + 6
        print(f"  Suite 3 PASSED: full 18-fiber dominance closed at m={dom_pair[0]} vs {dom_pair[1]}; all 11,735 minimal loops <= 0.")
    else:
        print("  Suite 3 PASSED: all 11,735 minimal zero-return loops, nested m=18..26 witnesses, and m=1..12 18-fiber frontier verified <= 0/+3.")


def run_suite_4(bank: dict) -> None:
    print("[Suite 4] Verifying inductive boundary rule, iterated multi-return defect transport & 6-mark discharge...")
    ch_mama = bank["all_charts"][("MAMA", 3)]
    assert verify_chart_191(ch_mama) == 0 and not is_common_cut_191(6, 3, ch_mama[2], ch_mama[3], 3)

    neutral_factors = [
        "BC", "BBB", "CCC", "AAAAAA", "AAAAABAC",
        "ABBBBBCAAAABCCCCCA", "MMM", "MCMCM", "MBMBM",
    ]
    neutral_charts = []
    for nf in neutral_factors:
        if "M" in nf:
            en = 0 if nf == "MMM" else (3 if nf == "MCMCM" else 6)
            ch = bank["all_charts"][(nf, en)]
            assert verify_chart_191(ch) == 0
            neutral_charts.append(ch)
        else:
            ch = synthesize_stage1_unmarked_chart(bank, nf)
            assert verify_chart_191(ch) <= 0
            neutral_charts.append(ch)

    starters_191 = [
        ("MABCMA",   bank["all_charts"][("MABCMA", 6)],   6,  1),
        ("MACBMA",   bank["all_charts"][("MACBMA", 6)],   6,  1),
        ("MAAAAAMA", bank["all_charts"][("MAAAAAMA", 6)], 3,  0),
        ("AAAAAA",   bank["unmarked"][("AAAAAA", 6)],     6,  0),
    ]
    for st_word, st_ch, st_dc, exp_dq in starters_191:
        cur_w, cur_c, cur_dc, cur_dq = st_word, st_ch, st_dc, exp_dq
        cur_v = verify_chart_191(cur_c, (cur_dc,))
        assert cur_v <= 0
        for step in range(4):
            idx = (step * 2 + len(st_word)) % len(neutral_factors)
            zf, zc = neutral_factors[idx], neutral_charts[idx]
            wz = len(zc[0])
            qz = sum(LETTER_Q[c] for c in zf)
            if "M" not in zf:
                assert zc[1] == qz
            vz = verify_chart_191(zc)
            acc = let_idx = 0
            while acc < cur_dc:
                acc += LETTER_W[cur_w[let_idx]]
                let_idx += 1
            assert acc == cur_dc
            nxt_w = cur_w[:let_idx] + zf + cur_w[let_idx:]
            nxt_c = insert_one_191(cur_c, cur_dc, zc, nxt_w)
            nxt_v = verify_chart_191(nxt_c, (cur_dc, cur_dc + wz))
            cur_dq += zc[1] - qz
            assert nxt_c[1] - sum(LETTER_Q[c] for c in nxt_w) == cur_dq
            assert nxt_v == cur_v + vz <= 0
            cur_w, cur_c, cur_dc, cur_v = nxt_w, nxt_c, cur_dc + wz, nxt_v

    starters = [
        ("MABBBMA", bank["bridges_1079"]["MABBBMA_9"][1],  3, 1),
        ("MACCCMA", bank["bridges_1079"]["MACCCMA_6"][1], 12, 1),
        ("MABBBAM", bank["bridges_1079"]["MABBBAM_9"][1], 12, 1),
    ]
    for st_word, st_tile, st_dc, exp_dq in starters:
        cur_w, cur_t, cur_dc, cur_dq = st_word, st_tile, st_dc, exp_dq
        cur_phi = verify_tile_1079(perm_word(cur_w), cur_t)
        assert cur_phi <= 0
        tr0 = trace_cut_1079(cur_t, cur_dc)
        assert tr0["valid"]
        for step in range(4):
            idx = (step * 2 + len(st_word)) % len(neutral_factors)
            zf, zc = neutral_factors[idx], neutral_charts[idx]
            wz, ez = len(zc[0]), zc[1]
            qz = sum(LETTER_Q[c] for c in zf)
            if "M" not in zf:
                assert ez == qz
            az = wz - ez
            vz = verify_chart_191(zc)
            acc = let_idx = 0
            while acc < cur_dc:
                acc += LETTER_W[cur_w[let_idx]]
                let_idx += 1
            assert acc == cur_dc
            nxt_t = insert_one_1079(cur_t, cur_dc, zc)
            nxt_w = cur_w[:let_idx] + zf + cur_w[let_idx:]
            nxt_phi = verify_tile_1079(perm_word(nxt_w), nxt_t)
            cur_dq += ez - qz
            e_cur = nxt_t[0] - 3 * len(nxt_t[2])
            q_cur = sum(LETTER_Q[c] for c in nxt_w)
            assert e_cur - q_cur == cur_dq
            tr_l = trace_cut_1079(nxt_t, cur_dc)
            tr_r = trace_cut_1079(nxt_t, cur_dc + wz)
            assert tr_l["valid"] and tr_r["valid"]
            assert tr_r["l_left"] == tr0["l_left"] + ez
            assert tr_r["k_left"] == tr0["k_left"] + az // 3
            assert tr_r["k_open"] == tr0["k_open"]
            assert nxt_phi == cur_phi + vz <= 0
            cur_w, cur_t, cur_dc, cur_phi, tr0 = nxt_w, nxt_t, cur_dc + wz, nxt_phi, tr_r

    for mw, me, cuts in (("MMM", 0, (1, 2)), ("MMM", 3, (1, 2)),
                         ("MCMCM", 3, (1, 4, 5, 8)), ("MBMBM", 6, (1, 4, 5, 8))):
        assert verify_chart_191(bank["all_charts"][(mw, me)], cuts) == 0
    print("  Suite 4 PASSED: two-cut rank invariants, cut persistence, and Phi <= 0 verified across iterated returns.")


def run_suite_5(bank: dict, d9: dict[tuple[int, ...], int]) -> None:
    print("[Suite 5] Running exhaustive small balanced mixed 6-mark necklace censuses...")
    pad9_cache: dict[tuple[int, ...], int] = {}

    def pad9(o: tuple[int, ...]) -> int:
        if o in pad9_cache:
            return pad9_cache[o]
        w = len(o)
        mx = 0
        for j in range(9 - w + 1):
            p = list(range(9))
            for i in range(w):
                p[j + i] = j + o[i]
            v = d9[tuple(p)]
            if v > mx:
                mx = v
        pad9_cache[o] = mx
        return mx

    # Precompute phase-0 tiles for substrings that occur in (#A=3,#B=#C=1,2) and (#A=6,#B=#C=1)
    # strictly from explicit verified seed charts + exact S_9 (w<=8) + (192) composition (zero upper-bound BFS!)
    def distinct_necklaces(na: int, nbc: int) -> list[str]:
        # Generate unique permutations of multiset (with first char 'A') via recursive multiset generator!
        counts = {"A": na - 1, "B": nbc, "C": nbc, "M": 6}
        rem_len = (na - 1) + 2 * nbc + 6
        seen = set()
        out = []
        buf = ["A"]

        def gen(left: int) -> None:
            if left == 0:
                s = "".join(buf)
                canon = min(s[r:] + s[:r] for r, ch in enumerate(s) if ch == "A")
                if canon not in seen:
                    seen.add(canon)
                    out.append(canon)
                return
            for ch in ("A", "B", "C", "M"):
                if counts[ch] > 0:
                    counts[ch] -= 1
                    buf.append(ch)
                    gen(left - 1)
                    buf.pop()
                    counts[ch] += 1

        gen(rem_len)
        return out

    inventories = [
        (3, 1, 3, 840),
        (3, 2, 3, 27720),
        (6, 1, 0, 12012),
    ]
    neck_lists = []
    needed_subs = set()
    for na, nbc, cap, exp_cnt in inventories:
        necks = distinct_necklaces(na, nbc)
        assert len(necks) == exp_cnt
        neck_lists.append((na, nbc, cap, necks))
        for c in necks:
            cc = c + c
            L = len(c)
            for i in range(L):
                for ln in range(1, min(8, L) + 1):
                    needed_subs.add(cc[i : i + ln])

    # Ensure prefixes/suffixes of needed_subs are included for DP
    closed_subs = set()
    for s in needed_subs:
        for i in range(len(s)):
            for j in range(i + 1, len(s) + 1):
                closed_subs.add(s[i:j])

    V: dict[str, list[int]] = {}
    tp: dict[str, list[tuple[int, int]]] = {}
    all_pr = bank["all_pr"]
    for s in sorted(closed_subs, key=lambda x: (len(x), x)):
        w = sum(LETTER_W[c] for c in s)
        row = [10000] * (w + 1)
        for e in range(w + 1):
            if (s, e) in all_pr:
                row[e] = min(row[e], all_pr[(s, e)])
        if w <= 8:
            sig = perm_word(s)
            for f in permutations(range(w)):
                fc = pad9(f)
                aft = tuple(sig[f[i]] for i in range(w))
                for e in range(w + 1):
                    v = 3 * (fc + pad9(aft[e:] + aft[:e])) - e * (w - e)
                    if v < row[e]:
                        row[e] = v
        for cut in range(1, len(s)):
            r1, r2 = V[s[:cut]], V[s[cut:]]
            u, v = len(r1) - 1, len(r2) - 1
            for j in range(u + 1):
                rj = r1[j]
                if rj >= 5000:
                    continue
                for k in range(v + 1):
                    rk = r2[k]
                    if rk >= 5000:
                        continue
                    cand = rj + rk + toll_192(u - j, k) + toll_192(v - k, j)
                    if cand < row[j + k]:
                        row[j + k] = cand
        vec = [(e, row[e]) for e in range(w + 1) if (e % 3 == 0 or (w - e) % 3 == 0) and row[e] <= 12]
        if vec:
            tp[s] = vec
        V[s] = row

    for (sw, se), pr in all_pr.items():
        if len(sw) > 8:
            w = sum(LETTER_W[c] for c in sw)
            if se % 3 == 0 or (w - se) % 3 == 0:
                tp.setdefault(sw, []).append((se, pr))
    for tw, tl in bank["bridges_1079"].values():
        e_t = tl[0] - 3 * len(tl[2])
        tp.setdefault(tw, []).append((e_t, verify_tile_1079(perm_word(tw), tl)))

    def can_cover(circ: str, b_tgt: int, cap: int) -> bool:
        L = len(circ)
        for rot in range(L):
            s = circ[rot:] + circ[:rot]
            if (s, b_tgt) in all_pr and all_pr[(s, b_tgt)] <= cap:
                return True
            dp0 = [[10000] * (b_tgt + 1) for _ in range(L + 1)]
            dp1 = [[10000] * (b_tgt + 1) for _ in range(L + 1)]
            dp0[0][0] = 0
            for i in range(L):
                r0, r1 = dp0[i], dp1[i]
                for ln in range(1, L - i + 1):
                    sub = s[i : i + ln]
                    if sub not in tp:
                        continue
                    d0_dst, d1_dst = dp0[i + ln], dp1[i + ln]
                    for e, pr in tp[sub]:
                        if e >= 3:
                            for u in range(b_tgt - e + 1):
                                m01 = r0[u] if r0[u] < r1[u] else r1[u]
                                if m01 < 10000 and m01 + pr < d1_dst[u + e]:
                                    d1_dst[u + e] = m01 + pr
                        else:
                            for u in range(b_tgt - e + 1):
                                if r0[u] < 10000 and r0[u] + pr < d0_dst[u + e]:
                                    d0_dst[u + e] = r0[u] + pr
                                if r1[u] < 10000 and r1[u] + pr < d1_dst[u + e]:
                                    d1_dst[u + e] = r1[u] + pr
            if dp1[L][b_tgt] <= cap:
                return True
        return False

    tot = 0
    for na, nbc, cap, necks in neck_lists:
        b_tgt = na + 3 * nbc + 3
        for c in necks:
            assert can_cover(c, b_tgt, cap), f"Failed necklace {c}"
        tot += len(necks)
        print(f"    Inventory (#A={na}, #B=#C={nbc}, cap={cap}): {len(necks)} / {len(necks)} necklaces PASSED.")
    assert tot == 40572
    print("  Suite 5 PASSED: 40,572 / 40,572 (100.000%) balanced mixed 6-mark necklaces verified.")


def verify_physical_circle(circ_word: str, items: list[tuple[str, object]]) -> None:
    sig = perm_word(circ_word)
    n = len(sig)
    na, nb, nc, nm = circ_word.count("A"), circ_word.count("B"), circ_word.count("C"), circ_word.count("M")
    b = 3 + sum(LETTER_Q[c] for c in circ_word)
    a = n - b
    assert nm == 6 and na >= 3 and na % 3 == 0 and nb == nc >= 1 and a == b and a % 3 == 0
    cap = 0 if na % 6 == 0 else 3
    mvs = compose_circle_universal(n, b, items)
    J = len(mvs)
    charge = 3 * J - a * b
    assert charge <= cap and J <= b_cap(n) and charge % 6 == (3 * na) % 6
    brd = [(sig[i] + b) % n for i in range(n)]
    assert apply_circ(brd, mvs) == list(range(n))


def run_suite_6(bank: dict) -> None:
    print("[Suite 6] Replaying end-to-end physical wrapped 4-cycle sorting words on S_N...")
    replayed = 0

    for k in range(1, 5):
        c_bk = build_pure_triple_neutral_chart(bank, "B" * (3 * k))
        br_mac = (
            bank["bridges_1079"]["MACCCMA_6"][1]
            if k == 1
            else insert_one_1079(
                bank["bridges_1079"]["MACCCMA_6"][1], 12, build_pure_triple_neutral_chart(bank, "C" * (3 * (k - 1)))
            )
        )
        unit_w = "MA" + "C" * (3 * k) + "MA" + "B" * (3 * k)
        verify_physical_circle(unit_w * 3, [("1079", br_mac), ("191", c_bk)] * 3)
        replayed += 1

    for m in range(1, 4):
        ch_mabcma = bank["all_charts"][("MABCMA", 6)]
        ch_macbma = bank["all_charts"][("MACBMA", 6)]
        c_bm = build_pure_triple_neutral_chart(bank, "B" * (3 * m))
        c_cm = build_pure_triple_neutral_chart(bank, "C" * (3 * m))
        unit1 = insert_one_191(ch_mabcma, 6, c_bm, "MAB" + "B" * (3 * m) + "CMA")
        unit2 = insert_one_191(ch_macbma, 6, c_cm, "MAC" + "C" * (3 * m) + "BMA")
        verify_physical_circle(("MAB" + "B" * (3 * m) + "CMA" + "C" * (3 * m)) * 3, [("191", unit1), ("191", c_cm)] * 3)
        verify_physical_circle(("MAC" + "C" * (3 * m) + "BMA" + "B" * (3 * m)) * 3, [("191", unit2), ("191", c_bm)] * 3)
        replayed += 2

    z_nest = "ABBBBBCAAAABCCCCCA"
    ch_nest = synthesize_stage1_unmarked_chart(bank, z_nest)
    ch_ma5_sp = insert_one_191(bank["all_charts"][("MAAAAAMA", 6)], 3, ch_nest, "MA" + z_nest + "AAAAMA")
    verify_physical_circle(
        "MA" + z_nest + "AAAAMAMMMM",
        [("191", ch_ma5_sp), ("191", bank["all_charts"][("MMM", 3)]), ("191", bank["all_charts"][("M", 0)])],
    )
    verify_physical_circle(
        "MA" + z_nest + "AAAAMAAAAMMMM",
        [
            ("191", ch_ma5_sp),
            ("191", bank["unmarked"][("AAA", 3)]),
            ("191", bank["all_charts"][("MMM", 3)]),
            ("191", bank["all_charts"][("M", 0)]),
        ],
    )
    replayed += 2

    c_a6 = bank["unmarked"][("AAAAAA", 6)]
    for k in range(1, 4):
        c_bk = build_pure_triple_neutral_chart(bank, "B" * (3 * k))
        c_ck = build_pure_triple_neutral_chart(bank, "C" * (3 * k))
        m1 = insert_one_191(bank["all_charts"][("MMM", 0)], 2, c_bk, "MM" + "B" * (3 * k) + "M")
        m_bb = insert_one_191(m1, 1, c_bk, "M" + "B" * (3 * k) + "M" + "B" * (3 * k) + "M")
        n1 = insert_one_191(bank["all_charts"][("MMM", 3)], 2, c_ck, "MM" + "C" * (3 * k) + "M")
        m_cc = insert_one_191(n1, 1, c_ck, "M" + "C" * (3 * k) + "M" + "C" * (3 * k) + "M")
        w_sig_l = "AAAM" + "B" * (3 * k) + "M" + "B" * (3 * k) + "MAAA"
        c_sig = insert_one_191(c_a6, 6, m_bb, w_sig_l)
        w_sig = w_sig_l + "M" + "C" * (3 * k) + "M" + "C" * (3 * k) + "M"
        verify_physical_circle(w_sig, [("191", c_sig), ("191", m_cc)])

        m_cb = insert_one_191(bank["all_charts"][("MCMCM", 3)], 4, c_bk, "MC" + "B" * (3 * k) + "MCM")
        m_bc = insert_one_191(bank["all_charts"][("MBMBM", 6)], 4, c_ck, "MB" + "C" * (3 * k) + "MBM")
        w_tau_l = "AAAMC" + "B" * (3 * k) + "MCMAAA"
        c_tau = insert_one_191(c_a6, 6, m_cb, w_tau_l)
        verify_physical_circle(w_tau_l + "MB" + "C" * (3 * k) + "MBM", [("191", c_tau), ("191", m_bc)])
        replayed += 2

    verify_physical_circle(
        "AMCMMMMAAAAAMB",
        [("191", bank["all_charts"][("AMCMMMMA", 6)]), ("191", bank["all_charts"][("AAAAMB", 6)])],
    )
    verify_physical_circle(
        "AAMBMAAMMACAMM",
        [("191", bank["all_charts"][("AAMBM", 6)]), ("1079", bank["bridges_1079"]["AAMMACAMM_6"][1])],
    )
    verify_physical_circle(
        "AAMCMAAMMABAMM",
        [("191", bank["all_charts"][("AAMCM", 3)]), ("1079", bank["bridges_1079"]["AAMMABAMM_9"][1])],
    )
    replayed += 3
    for (kw, ke), ch in bank["all_charts"].items():
        if len(kw) == 14 and ke == 12:
            verify_physical_circle(kw, [("191", ch)])
            replayed += 1

    rng = random.Random(20261201)
    atoms = ("BC", "CB", "BBB", "CCC", "AAAAAA", "AAAAABAC", "ABBBBBCAAAABCCCCCA")
    for trial in range(60):
        odd_a = (trial % 2 == 1)
        z1 = "".join(rng.choice(atoms) for _ in range(rng.randint(1, 3)))
        z2 = "".join(rng.choice(atoms) for _ in range(rng.randint(1, 3)))
        diff_bc = (z1.count("B") + z2.count("B")) - (z1.count("C") + z2.count("C"))
        if diff_bc > 0:
            z2 += "C" * diff_bc
        elif diff_bc < 0:
            z2 += "B" * (-diff_bc)
        cz1 = synthesize_stage1_unmarked_chart(bank, z1)
        cz2 = synthesize_stage1_unmarked_chart(bank, z2)
        c1 = insert_one_191(bank["all_charts"][("MABCMA", 6)], 6, cz1, "MAB" + z1 + "CMA")
        c2 = insert_one_191(bank["all_charts"][("MACBMA", 6)], 6, cz2, "MAC" + z2 + "BMA")
        w = "MAB" + z1 + "CMAMAC" + z2 + "BMAMAMA" + ("AAA" if odd_a else "")
        items = [("191", c1), ("191", c2), ("191", bank["all_charts"][("MAMA", 3)])]
        if odd_a:
            items.append(("191", bank["unmarked"][("AAA", 3)]))
        verify_physical_circle(w, items)
        replayed += 1

    assert replayed >= 120
    print(f"  Suite 6 PASSED: {replayed} full physical balanced mixed 6-mark circles sorted & replayed on S_N.")


def main() -> None:
    full_dom = "--full-dominance" in sys.argv[1:]
    t0 = time.time()
    print("=" * 80)
    print("AGY-21 Verifier (Python): The Balanced Mixed Six-Mark Lemma")
    print("=" * 80)
    bank = build_verified_bank()
    d9 = build_exact_ball(9)
    print(
        f"[Init] Verified {len(bank['unmarked'])} unmarked + {len(bank['all_charts'])} total chart entries, "
        f"{len(bank['stage1_bridges'])} Stage-1 bridges, and {len(bank['bridges_1079'])} (1079) bridges."
    )
    run_suite_1(bank)
    run_suite_2(bank, d9)
    run_suite_3(bank, d9, full_dom)
    run_suite_4(bank)
    run_suite_5(bank, d9)
    run_suite_6(bank)
    print("=" * 80)
    print(f"ALL 6 SUITES PASSED PERFECTLY in {time.time() - t0:.2f}s.")
    print("=" * 80)


if __name__ == "__main__":
    main()
