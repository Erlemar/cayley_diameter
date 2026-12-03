"""Standalone Python Verifier for Task AGY-24:
Residual Marked-Gap Offset Transfer, Unconditional Equation (1108) Seam
Obstructions, the 81,010,368-Core Single-Interval Six-Mark Theorem, and the
873,600-Core Separated Weak Odd-Factor Theorem.

Run cleanly with:
    python3 -B -W error verify_residual_gap_offset_transfer.py
"""
from __future__ import annotations

from functools import lru_cache
from itertools import permutations
import time

LETTER_W = {"A": 2, "B": 3, "C": 3, "M": 1}
LETTER_Q = {"A": 1, "B": 2, "C": 1, "M": 0}
CH_ID = {"A": 0, "B": 1, "C": 2, "M": 3}
INF = 63
MENU_MIN_D = -6
MENU_MAX_D = 9
MENU_ND = MENU_MAX_D - MENU_MIN_D + 1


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
    return (a, d)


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


def cap_b_n(n: int) -> int:
    assert n == 9 or n >= 11
    return (n * n + 15) // 12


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


def apply_circ(p: list[int], mvs: list[int]) -> list[int]:
    arr = list(p)
    n = len(arr)
    for mv in mvs:
        s = (abs(mv) - 1) % n
        i0, i1, i2, i3 = s, (s + 1) % n, (s + 2) % n, (s + 3) % n
        if mv > 0:
            arr[i0], arr[i1], arr[i2], arr[i3] = arr[i1], arr[i2], arr[i3], arr[i0]
        else:
            arr[i0], arr[i1], arr[i2], arr[i3] = arr[i3], arr[i0], arr[i1], arr[i2]
    return arr


def invert_word(w: list[int]) -> list[int]:
    return [-m for m in reversed(w)]


def shift_word(n: int, off: int, w: list[int]) -> list[int]:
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


def verify_chart_191(ch: tuple[list[int], int, list[int], list[int]], req_cuts: list[int] | None = None) -> int:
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
    if req_cuts:
        for dc in req_cuts:
            assert is_common_cut_191(n, e, front, back, dc)
    return 3 * (len(front) + len(back)) - e * (n - e)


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
        raise AssertionError("Incompatible block exchange")
    return out


def join_two(left, right):
    sig1, e1, f1, b1 = left
    sig2, e2, f2, b2 = right
    n, h = len(sig1), len(sig2)
    assert ((n - e1) % 3 == 0 or e2 % 3 == 0) and ((h - e2) % 3 == 0 or e1 % 3 == 0)
    size = n + h
    first = list(f1) + shift_word(size, n, f2) + exchange_blocks(e1, n - e1, e2, size)
    second = exchange_blocks(n - e1, h - e2, e1, size) + list(b1) + shift_word(size, n, b2)
    return (list(sig1) + [n + v for v in sig2], e1 + e2, first, second)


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
    for _, at, inner in pieces:
        first.extend(shift_word(size, at, inner[2]))
    first.extend(advance(front))
    mid = [max(cuts[j], b) if signs[j] > 0 else min(cuts[j], b) for j in range(len(cuts))]
    if mid != cuts:
        first.extend(stage_one_interval(n, packets, cuts, mid))
        cuts = mid

    second = advance(shift_word(n, b, back))
    if cuts != goals:
        second.extend(stage_one_interval(n, packets, cuts, goals))
    second = shift_word(size, -offset, second)
    for _, at, inner in pieces:
        second.extend(shift_word(size, at, inner[3]))

    old_idx = [i + sum(len(inner[0]) for d, _, inner in pieces if d <= i) for i in range(n)]
    embedded = list(range(size))
    for i in range(n):
        embedded[old_idx[i]] = old_idx[sig[i]]
    for _, at, inner in pieces:
        for j, v in enumerate(inner[0]):
            embedded[at + j] = at + v

    cross_area = offset * (size - offset) - b * (n - b) - inside_area
    assert len(first) + len(second) == len(front) + len(back) + inside_len + cross_area // 3
    res = (embedded, offset, first, second)
    assert verify_chart_191(res) == verify_chart_191(tile) + (3 * inside_len - inside_area)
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
        sig, e, front, back = tiles[0]
        assert len(sig) == n and e == b
        return list(front) + shift_word(n, b, back)
    u_all: list[int] = []
    v_all: list[int] = []
    atoms: list[tuple[int, int, int]] = []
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


def dihedral_4(w: str, e: int, front: list[int], back: list[int]):
    n = word_w(w)

    def mir(seq: list[int]) -> list[int]:
        return [(-1 if m > 0 else 1) * (n - abs(m) - 2) for m in seq]

    inv_w = w.translate(str.maketrans("BC", "CB"))
    rev_inv = inv_w[::-1]
    rev_w = w[::-1]
    ub, uf = invert_word(back), invert_word(front)
    return (
        (w, e, front, back),
        (rev_inv, n - e, mir(front), mir(back)),
        (inv_w, n - e, ub, uf),
        (rev_w, e, mir(ub), mir(uf)),
    )


# ============================================================================
# Self-Contained 277-Orbit Irreducible Guarded Seed Bank + Neutral Loop Seeds
# ============================================================================

AGY24_SEEDS_277 = (
    "AAAAA 3 3 5 5 -4 1 -4 1 7 -4 7",
    "AAAAAB 7 -3 6 4 2 9 -7 -8 5 6 5 -7 -2 5 -8 4",
    "AAAAAMA 4 0 3 -6 3 2 8 -6 -7 4 -2 -3 -9 -6 -10",
    "AAAAAMA 6 0 3 2 -5 -6 -5 -2 -6 -3 9 -6 -3 9 -6 -7 -10",
    "AAAAAMMA 5 0 5 -6 -8 3 2 -5 8 -6 -7 4 -2 -3 -9 -6 -10 -11",
    "AAAAAMMMA 6 0 14 -4 10 -7 -8 1 11 6 -8 5 -10 4 1 -7 4 -7 -4 -8 11",
    "AAAAB 6 0 3 2 -5 -6 -3 5 -4 8 6 5 2",
    "AAAABA 9 -3 5 2 -5 7 6 -9 -2 -3 6 9 -3 6",
    "AAAABB 9 0 3 7 6 -9 -4 -1 5 -3 8 6 -4 11 9 6 5 2",
    "AAAAMA 5 3 0 -4 -5 2 -1 8 -5 8 -5 3 2 -6",
    "AAAAMAA 6 0 4 4 -7 1 4 6 -4 -1 -5 -8 10 9 7 6 4",
    "AAAAMAMA 5 0 9 -7 -9 -10 8 -4 6 1 -4 -5 -7 -4 -1 10 -7 -4",
    "AAAAMB 6 0 6 8 -5 2 8 -5 -6 -4 7 -5 2 -5 2",
    "AAAAMM 4 0 1 2 -4 -6 3 -6 -7 4 2",
    "AAAAMMAMMA 7 0 5 -12 -9 2 6 5 -7 10 -8 -4 -5 -8 -9 -11 -12 7 -9 6 3 -9 2 6",
    "AAAAMMMAA 6 0 4 -9 2 -5 -6 -7 -8 -9 6 -3 12 -9 6 -4 12 -9 6 5 2",
    "AAAB 3 3 3 1 -4 1 -4 6 -4 3",
    "AAAB 6 3 1 4 -1 3 -1 4 -5 6",
    "AAABA 5 0 6 -2 -4 -6 -7 5 3 6 5 -7 -2",
    "AAABMA 6 0 2 5 4 -4 -1 7 -4 -1 7 -4 -5 -8 -9",
    "AAABMMB 9 -3 4 -9 -10 4 7 -4 -1 6 5 -2 -7 5 4 -8 -9",
    "AAAM 3 3 5 -2 4 -2 1 -3",
    "AAAMAA 3 3 9 -5 -7 -8 6 -2 4 -3 1 -3",
    "AAAMAAA 6 0 5 -9 3 2 -5 -6 -5 -2 -6 -3 9 8 -5 8 -5",
    "AAAMAAMA 5 0 2 2 -5 -7 -8 5 -3 -9 -6 11 -9 -10 7 5 4 2",
    "AAAMAAMMA 6 0 4 -9 2 -5 -6 -7 -8 5 -3 -9 -6 11 -9 -10 7 5 4 2 -12",
    "AAAMAB 6 0 4 -7 -8 5 4 -4 -1 7 -4 -1 6 -4 -5",
    "AAAMAM 4 0 2 -5 2 -4 7 -5 2 -5 2",
    "AAAMAMA 6 3 1 4 -4 -1 -5 -6 3 -1 9 -6 9 -6 4 -7",
    "AAAMAMAA 5 0 2 2 -5 -7 -8 6 -3 -9 -6 11 -9 -10 7 5 4 2",
    "AAAMAMB 9 0 6 3 6 2 5 -8 -9 -2 -3 -5 7 6 -8",
    "AAAMB 4 3 8 7 -4 6 1 -4 -5 1 -2 -4",
    "AAAMB 7 3 1 5 -1 3 -1 -4 7 5 3",
    "AAAMBA 6 0 9 8 -9 6 -2 -3 5 -8 5 4 6 5 -2",
    "AAAMBB 6 -3 9 -3 -5 -6 4 2 -8 -5 -9 -6 -5 8 -2 -5",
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
    "AABAMM 6 -3 7 -2 -3 -5 -7 -8 6 4 5 -2",
    "AABB 4 0 2 3 2 5 4 -2 -3 -6 -7",
    "AABB 6 0 7 7 -2 -3 5 -6 5 4 -2",
    "AABBMA 6 -3 4 3 2 -5 -6 -5 -2 -6 -3 8 -6 -7 -9 -10",
    "AABC 6 0 7 7 4 3 6 2 -4 -5 -2",
    "AABMA 4 -3 4 3 -6 3 2 6 5 -2",
    "AABMA 6 -3 4 3 2 -5 -6 -2 -3 6",
    "AABMA 7 3 2 4 -7 -1 4 -1 7 4 -5",
    "AABMAA 6 0 2 3 -6 6 -3 6 -3 9 8 6 5 2 1",
    "AABMC 5 0 2 -6 3 -4 7 -4 2 -5 2 1 -6",
    "AAMA 3 3 5 -2 4 -3 1 -3",
    "AAMAAAMA 6 0 3 -10 -7 4 -6 9 -6 5 3 -1 -2 -7 -4 -8 -5 -10 -7",
    "AAMAAAMB 9 -3 7 11 -7 10 9 8 4 7 -5 7 6 3 -1 -2 -4 -5 10 -7",
    "AAMAAAMMA 6 0 15 11 8 7 5 4 -1 4 -6 3 -9 -10 -6 2 -7 5 -7 -8 11",
    "AAMAAB 6 0 2 -7 4 -5 6 9 6 3 -1 -2 -4 -5 -7",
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
    "AAMAMMA 5 0 6 -7 -8 5 3 2 -4 6 5 -2 -3",
    "AAMB 3 0 4 -1 -3 -4 2 -3",
    "AAMBA 4 3 1 2 -4 -6 3 2 7 -5 -6 3",
    "AAMBA 7 3 8 4 7 1 -4 5 1 4 -6",
    "AAMBAMA 9 0 5 6 2 5 -8 -9 -2 -4 6 5 3 9 -6",
    "AAMBB 6 0 3 -6 -7 4 5 4 -1 4 -6 -1 4",
    "AAMBBA 9 3 10 7 10 6 9 4 7 2 -5 6 -8 -2 5 4",
    "AAMBBMAMA 6 0 9 10 9 8 -4 -5 8 2 -5 -6 -9 -10 -11 8 -5 -2 13 -11 8 7 -4 -12 -14",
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
    "ABBMA 6 0 7 4 -1 3 -6 -7 2 5 -3 -4 7",
    "ABBMA 8 0 4 -8 2 5 -8 3 2 6 -3",
    "ABBMAB 11 0 3 -8 10 9 3 -1 6 3 2 9 6 -3",
    "ABBMAC 5 0 7 -2 -8 -9 6 -3 -4 -5 9 8 7 -10 6 4 -2 -3",
    "ABBMB 6 -3 4 -8 5 1 4 -4 -1 6 -4 -5 -7 -8",
    "ABBMMMA 10 0 2 9 8 3 -1 6 3 2 9 6 -3",
    "ABC 3 3 4 -5 -2 4 -3 -3 2",
    "ABC 5 3 6 1 1 -4 -5 3 -5",
    "ABMA 3 0 3 1 -4 1 -4 -4",
    "ABMAAMA 9 0 8 9 8 -10 5 8 1 4 7 4 -1 7 4",
    "ABMAB 3 0 3 1 -4 1 7 6 -4 -5 -8",
    "ABMAB 8 0 4 -2 3 7 6 3 6 2 5",
    "ABMAC 3 0 3 -6 -2 -3 -6 -7 5 -2 -3",
    "ABMAC 8 0 6 1 8 5 4 -6 -7 -1 4",
    "ABMAMA 3 3 0 -6 8 -6 4 -2 -3 1 -7 -4",
    "ABMAMA 9 3 1 7 -1 3 -4 2 7 5",
    "ABMAMMA 6 -3 4 -8 5 1 4 -4 -1 -5 -6 -7 4 -8",
    "ABMB 6 -3 3 5 1 4 -1 4",
    "ABMC 3 -3 3 1 -4 1 -4 -5",
    "ABMC 6 3 5 1 4 -6 1 4 -3 4",
    "ABMMA 3 0 1 1 -4 -1 6 -4 -5",
    "ABMMA 6 0 6 5 1 4 -6 1 4",
    "ABMMAB 6 0 10 -4 -6 8 5 2 1 -4 -6 -7 5 -4 7",
    "ABMMB 9 3 4 -2 3 6 -7",
    "ABMMMA 6 0 3 5 1 4 4 -1 4 7 6",
    "ABMMMA 7 0 1 5 -1 4 -1 4 7 6",
    "AMAAAAMA 6 0 6 7 -2 -3 6 5 4 7 -5 -2 10 8 7 -4 -9 7 -11",
    "AMAAAB 6 0 4 -7 -8 5 4 -5 -2 7 6 -3 1 6 -3",
    "AMAAAMAMA 6 0 13 -5 -7 -8 -10 -12 9 6 -2 -3 6 -8 5 4 9 8 -5 -2 12",
    "AMAAAMM 5 0 2 2 -5 -4 -5 2 8 7 -5 2 -5",
    "AMAAB 4 3 1 2 -4 -5 2 7 6 -5 2 -5",
    "AMAABMA 9 0 2 6 -9 -3 5 4 2 1 -6 9 8 5 4",
    "AMAAMAAMAM 7 0 8 5 3 -8 -12 -9 6 2 5 9 8 -10 -5 13 -2 -6 -7 12 5 10 -7 -8",
    "AMAAMAB 9 0 3 5 -8 -9 -2 5 -2 4 -7 4 1 -7 -8",
    "AMAAMAMA 4 3 0 -7 -8 5 -3 10 -8 -9 6 -3 2 -4 1 -5",
    "AMAAMAMA 6 3 0 -5 -2 8 -5 -2 8 -9 7 -4 1 6 -4 -5 -10 -7",
    "AMAAMAMB 9 0 2 -10 7 -3 -4 -1 -5 -6 3 2 -7 -4 9 -7 -8 -10",
    "AMAAMB 5 3 2 2 -5 -4 -5 2 7 6 -5 2 -5 -8",
    "AMAAMB 9 3 4 7 -8 4 7 -1 3 2",
    "AMAAMBMA 9 0 1 7 -3 -4 -1 -5 -6 3 2 -7 -4 9 -7 -8 -10 -11",
    "AMAAMMA 2 0 5 -7 4 -2 -3 1 -7",
    "AMAAMMA 5 0 8 7 -2 -3 6 5 1 4 3 -4 7",
    "AMAAMMMA 6 0 4 -8 5 1 4 -4 -1 7 6 -3 -8 6 5",
    "AMAB 2 0 4 4 -2 -3 1",
    "AMAB 6 0 1 4 -1 3 2",
    "AMABB 6 0 7 7 1 -4 6 5 1 4 -3 6 5",
    "AMAMA 3 3 0 -3 5 -3 1 -4 1",
    "AMAMAB 9 3 6 4 2 -5 8 6 -7 2",
    "AMAMABMA 9 0 6 7 6 -9 -10 4 7 -3 -4 -1 -5 -6 3 2 -7 10",
    "AMAMAMA 5 0 6 5 -2 5 -7 4 3 6 5 -2 -7",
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
    "AMBAMB 6 0 3 2 -5 -6 5 4 -2 -3 -6 -7 -8 5 -9",
    "AMBAMB 9 0 3 8 4 7 -2 4 3 1 7 -4",
    "AMBAMC 6 0 5 -3 4 1 -7 4 6 5 4 -7 -8 -1 4",
    "AMBAMM 6 0 8 -1 -2 -4 7 -4 3 -5 -6",
    "AMBB 6 3 3 2 -3 -6 3 2 6 5",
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
    "AMBMB 7 3 1 5 3 -1 6 3 2 -4 7",
    "AMBMB 9 3 4 2 -3 6 -7",
    "AMBMC 4 -3 5 -1 -2 -4 -5 3 6 5",
    "AMBMMC 8 -3 1 6 -2 4 3 1 7 6",
    "AMBMMMA 6 0 1 -6 5 -2 5 -2 8 7 5 4 1",
    "AMMAAB 8 -3 4 2 -5 7 6 3 2 6",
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
    "AMMMAMB 5 0 3 -7 4 3 -4 -1 6 -4 -1 -5 -7",
    "AMMMB 2 3 2 -5 -2 5 5 -2",
    "AMMMB 6 3 4 -5 2 -5 -5 2",
    "AMMMMA 3 0 2 -2 -3 5 -2 5",
    "AMMMMB 3 3 0 -5 -2 6 5 -3 -4 1",
    "AMMMMB 6 3 0 -1 4 -1 4 3 -5 -6",
    "AMMMMMB 6 -3 3 2 -5 -6 -2 -3 -4 -5",
    "AMMMMMMA 3 0 2 -2 -3 -5 -2 7 -5 -6",
    "BAAAMB 6 -3 9 -5 2 9 8 -5 2 8 -5 -6 -5 8 -2 -5",
    "BAAAMM 6 -3 6 -3 -5 -7 -8 6 4 5 -2 -3",
    "BAAB 7 0 2 6 5 -1 -2 5 4 -1",
    "BAAC 4 0 3 -7 -3 -4 6 -3 -4 2 7",
    "BAAMAMB 9 -3 7 10 4 3 -6 9 8 7 -3 -4 -5 2 -6 9 -6",
    "BAAMB 8 0 6 7 -8 4 7 3 6 3 2",
    "BAB 5 -3 2 4 3 3 2",
    "BAC 3 -3 1 -3 -3 -4 2",
    "BAMAAMB 8 -3 7 10 -6 9 8 7 3 6 6 5 -2 4 9 -6 4 3",
    "BAMAMB 6 0 3 4 3 -6 -4 -5 -6 3 2 9 -6 9 8",
    "BAMAMC 6 0 3 4 3 -6 4 -3 -5 -6 -7 4 2 -8 -9",
    "BAMB 3 3 1 1 -5 6 4 -1 -3 -5",
    "BAMB 6 3 6 6 1 -2 5 3 -4 3",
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
    "BBMCMBM 9 0 11 7 -10 -10 -12 -5 -6 3 -6 9 8 7 6 -3 -4 2 -5 9 8",
    "BCB 6 0 4 6 5 3 -4 2 2",
    "BMAAAM 5 -3 2 -6 3 -4 -5 3 8 -5 2 -6",
    "BMAAMC 6 0 7 -9 6 -3 6 -8 5 4 6 5 -2 -3 -7",
    "BMAAMM 6 0 7 -2 -4 7 -4 3 -5 -6 -2",
    "BMAMAM 4 0 2 -3 -4 6 4 -2 -3 -5 -7",
    "BMAMAM 6 0 3 4 3 -6 -2 -3 -5 7 6",
    "BMAMB 4 3 6 2 1 -4 -7 1 -4 -4 7 6",
    "BMAMC 4 -3 4 -2 -4 -5 3 6 5 -2",
    "BMAMM 6 3 2 5 4 -2 3 1",
    "BMB 3 0 1 -3 3 -2 -2",
    "BMB 6 0 2 3 -4",
    "BMBMC 6 -6 2 3 -6 5 4 3 -6 -7 2",
    "BMCMB 5 -6 4 -6 -7 4 3 6 5 -2 -3",
    "BMM 2 0 0 -2 -2",
    "BMMB 2 0 0 5 4 -2 -3",
    "BMMB 6 0 2 3 -5 2 5",
    "BMMC 3 0 4 -3 1 -5 -2 -3",
    "BMMMB 6 0 4 6 5 3 -4 3 2",
    "BMMMC 3 0 4 2 1 -4 1 -4 -5",
    "M 0 0 0",
    "MAAMBBM 9 0 10 9 5 8 3 6 -7 -10 2 5 8 4 -1",
    "MABMAM 6 0 6 -6 3 -6 -7 2 5 4 -1",
    "MBMAAMBM 8 0 10 -4 7 6 -9 -11 1 -4 6 5 -8 5 -3 -4 -6 9 8",
    "MBMAMBM 6 -3 8 7 -4 7 -9 6 5 1 4 6 -3 -4",
    "MMM 0 0 0",
)

NEUTRAL_LIFT_SEEDS = (
    "BC 3 0 1 -1 -2 -3",
    "BBB 6 0 3 -6 3 -6 -2 -2 5",
    "BBCC 6 0 6 -8 5 5 3 -9 -6 6 9 -3 -4 2 -5",
    "BCBC 6 0 3 -3 6 4 4 -3 7 -4 2 -5 -6 -8 -9",
    "AAAAAA 6 0 3 2 -5 -6 6 -3 6 -4 9 8 6 5 2",
    "AAAAABAC 9 0 9 -3 4 -7 4 -13 10 9 8 7 9 8 7 6 5 12 11 10 9 8 4 -1 7 4 -1 -13 -14 12",
    "ABACA 6 3 8 -2 -9 6 -9 -3 -4 -5 -6 -4 -5 2 2 -6",
    "AABCA 6 -3 5 4 2 -5 -9 -6 6 9 -3 6 5 2",
)


def build_verified_bank() -> dict:
    assert len(AGY24_SEEDS_277) == 277
    guarded: dict[tuple[str, int], dict] = {}
    unmarked_lift: dict[tuple[str, int], tuple] = {}

    for ln in AGY24_SEEDS_277:
        ps = ln.split()
        w, e, pr, fsz = ps[0], int(ps[1]), int(ps[2]), int(ps[3])
        mvs = [int(x) for x in ps[4:]]
        assert 0 <= fsz <= len(mvs)
        n = word_w(w)
        assert e % 3 == 0 or (n - e) % 3 == 0
        f, b = mvs[:fsz], mvs[fsz:]
        for dw, de_off, df, db in dihedral_4(w, e, f, b):
            ch = (perm_word(dw), de_off, df, db)
            assert verify_chart_191(ch, boundaries(dw)) == pr
            dq = word_q(dw)
            fc = {"w": dw, "n": n, "qw": dq, "e": de_off, "de": de_off - dq, "price": pr, "ch": ch}
            k = (dw, de_off)
            if k not in guarded or pr < guarded[k]["price"]:
                guarded[k] = fc
    assert len(guarded) == 1024

    nxt = [[-1, -1, -1, -1]]
    specs: list[list[tuple[int, int, int, str, int]]] = [[]]
    for fc in guarded.values():
        u = 0
        for c in fc["w"]:
            cid = CH_ID[c]
            if nxt[u][cid] == -1:
                nxt[u][cid] = len(nxt)
                nxt.append([-1, -1, -1, -1])
                specs.append([])
            u = nxt[u][cid]
        specs[u].append((fc["de"], max(-15, fc["price"]), 1 if fc["e"] >= 3 else 0, fc["w"], fc["e"]))
    has_out = [any(x != -1 for x in row) for row in nxt]

    for ln in NEUTRAL_LIFT_SEEDS:
        ps = ln.split()
        w, e, pr, fsz = ps[0], int(ps[1]), int(ps[2]), int(ps[3])
        mvs = [int(x) for x in ps[4:]]
        f, b = mvs[:fsz], mvs[fsz:]
        for dw, de_off, df, db in dihedral_4(w, e, f, b):
            ch = (perm_word(dw), de_off, df, db)
            assert verify_chart_191(ch) == pr
            unmarked_lift[(dw, de_off)] = ch

    return {"guarded": guarded, "unmarked_lift": unmarked_lift, "nxt": nxt, "specs": specs, "has_out": has_out}


# ============================================================================
# Suite 1: Unconditional Equation (1108) All-Length Closed-Interface Obstructions
# ============================================================================

def inv_count(row: tuple[int, ...] | list[int]) -> int:
    return sum(a > b for i, a in enumerate(row) for b in row[i + 1 :])


@lru_cache(maxsize=None)
def sortable_1108(row: tuple[int, ...], bud: int) -> bool:
    if all(a < b for a, b in zip(row, row[1:])):
        return True
    n = len(row)
    if n < 4:
        return False
    for st in range(n - 3):
        a, b, c, d = row[st : st + 4]
        cp = 2 * ((b > a) + (c > a) + (d > a))
        if cp <= bud and sortable_1108(row[:st] + (b, c, d, a) + row[st + 4 :], bud - cp):
            return True
        cn = 2 * ((a < d) + (b < d) + (c < d))
        if cn <= bud and sortable_1108(row[:st] + (d, a, b, c) + row[st + 4 :], bud - cn):
            return True
    return False


def verify_suite1_1108_obstructions(vb: dict) -> None:
    loc: dict[str, list[tuple[tuple[int, ...], tuple[int, ...], int]]] = {}
    cinv: dict[str, int] = {}
    for ch in "MABC":
        sig = perm_word(ch)
        cinv[ch] = inv_count(sig)
        cur = []
        for ord_p in permutations(range(len(sig))):
            for e in range(len(ord_p) + 1):
                s, t = ord_p[:e], ord_p[e:]
                y = tuple(sig[i] for i in t + s)
                cur.append((s, t, inv_count(ord_p) + inv_count(y) - len(s) * len(t)))
        loc[ch] = cur

    def prove_tile_lb_gt(u: str, req_e: int, max_v: int) -> bool:
        sig = perm_word(u)
        n = len(sig)
        sites = boundaries(u)
        suf = [sum(cinv[c] for c in u[k:]) for k in range(len(u) + 1)]
        violated = False

        def dfs(k: int, cs: tuple[int, ...], ct: tuple[int, ...], bare: int) -> None:
            nonlocal violated
            if violated or len(cs) > req_e or len(ct) > n - req_e or bare - suf[k] > max_v:
                return
            if k == len(u):
                p = cs + ct
                y = tuple(sig[i] for i in ct + cs)
                for bud in range(0, max_v - bare + 1, 2):
                    for b1 in range(0, bud + 1, 2):
                        if sortable_1108(p, b1) and sortable_1108(y, bud - b1):
                            violated = True
                            return
                return
            base = sites[k]
            for s, t, lpr in loc[u[k]]:
                dfs(k + 1, cs + tuple(base + x for x in s), ct + tuple(base + x for x in t), bare + lpr)
                if violated:
                    return

        dfs(0, (), (), 0)
        return not violated

    sub_lb_cache: dict[str, dict[int, int]] = {}

    def get_sub_lb(u: str) -> dict[int, int]:
        if u in sub_lb_cache:
            return sub_lb_cache[u]
        res: dict[int, int] = {}
        n = word_w(u)
        na = u.count("A")
        if n < 4:
            sig = perm_word(u)
            for e in range(n + 1):
                if (e % 3 == 0 or (n - e) % 3 == 0) and sig[e:] + sig[:e] == list(range(n)):
                    res[e] = -e * (n - e)
            sub_lb_cache[u] = res
            return res
        if n == 4:
            sig = perm_word(u)
            if any((sig[i] - sig[0]) % 4 != i for i in range(4)):
                sub_lb_cache[u] = res
                return res
        par = 3 * (na % 2)
        cands = (-6, 0, 6) if par == 0 else (-9, -3, 3, 9)
        for e in range(n + 1):
            if e % 3 != 0 and (n - e) % 3 != 0:
                continue
            lb = par + 12
            for cv in cands:
                if not prove_tile_lb_gt(u, e, cv):
                    lb = cv
                    break
            res[e] = lb
        sub_lb_cache[u] = res
        return res

    def partition_lb(W: str) -> tuple[int, int, int]:
        L, Q = len(W), word_q(W)
        dp: list[dict[int, int]] = [{} for _ in range(L + 1)]
        dp[0][0] = 0
        for i in range(L):
            for j in range(i + 1, L + 1):
                m = get_sub_lb(W[i:j])
                for pe, pv in dp[i].items():
                    for te, tv in m.items():
                        ne, nv = pe + te, pv + tv
                        if ne not in dp[j] or nv < dp[j][ne]:
                            dp[j][ne] = nv
        b_all = min(dp[L].values(), default=999)
        b_d1 = dp[L].get(Q + 1, 999)
        b_d12 = min(dp[L].get(Q + 1, 999), dp[L].get(Q + 2, 999))
        return (b_all, b_d1, b_d12)

    for w in ("MAM", "MMA"):
        assert partition_lb(w) == (999, 999, 999)
    for w in ("MBM", "MCM", "MAMA", "MAAM", "MMAA", "MAAAMA", "MAAAAM"):
        b_all, b_d1, b_d12 = partition_lb(w)
        assert b_all == 6 and b_d1 >= 6 and b_d12 == 6
        if w == "MAAAMA":
            assert b_d1 == 12
    for w in ("MMB", "MMC", "BMCM", "CMBM"):
        b_all, b_d1, _ = partition_lb(w)
        assert b_all == 0 and b_d1 == 6
    assert vb["guarded"][("MMB", 2)]["price"] == 0
    assert vb["guarded"][("MMC", 3)]["price"] == 0
    for w in ("MAMAM", "MMAAM", "MAAMM"):
        assert partition_lb(w) == (6, 6, 6)

    print(
        "[Suite 1 PASS] Equation (1108) all-length closed-interface obstructions verified:\n"
        "  - 9 all-discrepancy closed marked-pair obstructions (MAM, MMA: INF; MBM, MCM, MAMA, MAAM, MMAA, MAAAMA, MAAAAM: V >= +6)\n"
        "  - 4 discrepancy-1 pair-offset transfer witnesses (MMB, MMC, BMCM, CMBM: V_{d=1} >= +6, V_{d!=1} = 0)\n"
        "  - 3 all-discrepancy closed 3-gap path obstructions (MAMAM, MMAAM, MAAMM: V >= +6 for all d, including d in {1,2})"
    )


# ============================================================================
# Linear & Circular Menu Helpers over VerifiedBank
# ============================================================================

def compute_menu(vb: dict, s: str) -> list[list[int]]:
    nxt, specs = vb["nxt"], vb["specs"]
    n = len(s)
    dp = [[[INF, INF] for _ in range(MENU_ND)] for _ in range(n + 1)]
    dp[0][-MENU_MIN_D][0] = 0
    cids = [CH_ID[c] for c in s]
    for i in range(n):
        dpi = dp[i]
        u = 0
        for j in range(i, n):
            u = nxt[u][cids[j]]
            if u == -1:
                break
            sp_u = specs[u]
            if not sp_u:
                continue
            dst_row = dp[j + 1]
            for s_de, s_pr, s_w, _, _ in sp_u:
                lo = 0 if s_de >= 0 else -s_de
                hi = MENU_ND - s_de if s_de >= 0 else MENU_ND
                for k in range(lo, hi):
                    d0, d1 = dpi[k]
                    nk = k + s_de
                    if d0 < INF:
                        nv = -15 if d0 + s_pr < -15 else d0 + s_pr
                        if nv <= 21 and nv < dst_row[nk][s_w]:
                            dst_row[nk][s_w] = nv
                    if d1 < INF:
                        nv = -15 if d1 + s_pr < -15 else d1 + s_pr
                        if nv <= 21 and nv < dst_row[nk][1]:
                            dst_row[nk][1] = nv
    return dp[n]


def reconstruct_circle_partition(vb: dict, s: str, cap: int) -> tuple[int, list[tuple[str, dict]]]:
    nxt, specs, guarded = vb["nxt"], vb["specs"], vb["guarded"]
    L = len(s)
    site_prefix = 0
    for rot in range(L):
        sr = s[rot:] + s[:rot]
        dp = [[[INF, INF] for _ in range(MENU_ND)] for _ in range(L + 1)]
        par: list[list[list[tuple[int, int, int, str, int] | None]]] = [
            [[None, None] for _ in range(MENU_ND)] for _ in range(L + 1)
        ]
        dp[0][-MENU_MIN_D][0] = 0
        for i in range(L):
            u = 0
            for j in range(i, L):
                u = nxt[u][CH_ID[sr[j]]]
                if u == -1:
                    break
                for s_de, s_pr, s_w, s_word, s_e in specs[u]:
                    lo = max(0, -s_de)
                    hi = min(MENU_ND, MENU_ND - s_de)
                    for k in range(lo, hi):
                        for wf in (0, 1):
                            old = dp[i][k][wf]
                            if old == INF:
                                continue
                            nv = max(-15, old + s_pr)
                            nk, nwf = k + s_de, wf | s_w
                            if nv <= 21 and nv < dp[j + 1][nk][nwf]:
                                dp[j + 1][nk][nwf] = nv
                                par[j + 1][nk][nwf] = (i, k, wf, s_word, s_e)
        if dp[L][3 - MENU_MIN_D][1] <= cap:
            tiles: list[tuple[str, dict]] = []
            ci, ck, cwf = L, 3 - MENU_MIN_D, 1
            while ci > 0:
                bp = par[ci][ck][cwf]
                assert bp is not None
                pi, pk, pwf, tw, te = bp
                tiles.append((tw, guarded[(tw, te)]))
                ci, ck, cwf = pi, pk, pwf
            tiles.reverse()
            return (site_prefix, tiles)
        site_prefix += LETTER_W[s[rot]]
    raise AssertionError(f"No circle partition found for {s}")


def solve_circle_bool(vb: dict, s: str, cap: int) -> bool:
    L = len(s)
    for rot in range(L):
        if s[rot] == "M" and compute_menu(vb, s[rot:] + s[:rot])[3 - MENU_MIN_D][1] <= cap:
            return True
    for rot in range(L):
        if s[rot] != "M" and compute_menu(vb, s[rot:] + s[:rot])[3 - MENU_MIN_D][1] <= cap:
            return True
    return False


# ============================================================================
# Suite 2: Opposite-Edge Parity Elimination, Pair-Offset Transfer, & Open Seam
# ============================================================================

def verify_suite2_opposite_edges(vb: dict, g30: list[str]) -> None:
    for a01 in (0, 1):
        for a23 in (0, 1):
            for a45 in (0, 1):
                v01_max = 3 * a01
                v23_max = -3 if a23 else 0
                v45_max = -3 if a45 else 0
                assert v01_max + v23_max + v45_max <= 3 * ((a01 + a23 + a45) % 2)

    gf9 = [f9_id(g) for g in g30]
    gap = [g.count("A") % 2 for g in g30]
    pair_m = [[compute_menu(vb, "M" + g30[i] + "M" + g30[j]) for j in range(30)] for i in range(30)]
    in_e30 = [[False] * 30 for _ in range(30)]
    e30_all: list[tuple[int, int]] = []
    e30_ge6: list[tuple[int, int]] = []
    for i in range(30):
        for j in range(30):
            if pair_m[i][j][1 - MENU_MIN_D][1] > 0:
                in_e30[i][j] = True
                e30_all.append((i, j))
                cap = 3 * ((gap[i] + gap[j]) % 2)
                if min(pair_m[i][j][1 - MENU_MIN_D]) > cap:
                    e30_ge6.append((i, j))
    assert len(e30_all) == 463 and len(e30_ge6) == 178

    def chk3(rA: list[list[int]], rB: list[list[int]], rC: list[list[int]], cap: int) -> bool:
        for dA in range(-3, 6):
            a0, a1 = rA[dA - MENU_MIN_D]
            if a0 == INF and a1 == INF:
                continue
            for dB in range(-3, 6):
                dC = 3 - dA - dB
                if dC < MENU_MIN_D or dC > MENU_MAX_D:
                    continue
                b0, b1 = rB[dB - MENU_MIN_D]
                if b0 == INF and b1 == INF:
                    continue
                c0, c1 = rC[dC - MENU_MIN_D]
                if c0 == INF and c1 == INF:
                    continue
                best = min(
                    a1 + min(b0, b1) + min(c0, c1),
                    min(a0, a1) + b1 + min(c0, c1),
                    min(a0, a1) + min(b0, b1) + c1,
                )
                if best <= cap:
                    return True
        return False

    opp_tot = opp_closed_tr = opp_open = 0
    for y0, y1 in e30_ge6:
        for y3, y4 in e30_ge6:
            vy2 = [y2 for y2 in range(30) if not in_e30[y1][y2] and not in_e30[y2][y3]]
            vy5 = [y5 for y5 in range(30) if not in_e30[y4][y5] and not in_e30[y5][y0]]
            for y2 in vy2:
                for y5 in vy5:
                    fa = (gf9[y0] // 3 + gf9[y1] // 3 + gf9[y2] // 3 + gf9[y3] // 3 + gf9[y4] // 3 + gf9[y5] // 3) % 3
                    fd = (gf9[y0] % 3 + gf9[y1] % 3 + gf9[y2] % 3 + gf9[y3] % 3 + gf9[y4] % 3 + gf9[y5] % 3) % 3
                    if fa != 0 or fd != 0:
                        continue
                    opp_tot += 1
                    cap = 3 * ((gap[y0] + gap[y1] + gap[y2] + gap[y3] + gap[y4] + gap[y5]) % 2)
                    if chk3(pair_m[y0][y1], pair_m[y2][y3], pair_m[y4][y5], cap) or chk3(
                        pair_m[y1][y2], pair_m[y3][y4], pair_m[y5][y0], cap
                    ):
                        opp_closed_tr += 1
                    else:
                        c = "M" + g30[y0] + "M" + g30[y1] + "M" + g30[y2] + "M" + g30[y3] + "M" + g30[y4] + "M" + g30[y5]
                        assert solve_circle_bool(vb, c, cap)
                        opp_open += 1
    assert (opp_tot, opp_closed_tr, opp_open) == (80560, 71270, 9290)
    print(
        "[Suite 2 PASS] Opposite-edge parity elimination & pair-offset / open-seam transfer verified:\n"
        "  - Algebraic parity elimination holds on all 8 parity tuples; E_30 shrinks 463 -> 178 edges\n"
        "  - All 80,560 parity-surviving opposite-edge G_30^6 cores certified (71,270 closed transfer + 9,290 open seam)"
    )


# ============================================================================
# Suite 3: 81,010,368-Core Single-Interval Six-Mark Theorem & Raw-Gap Reduction
# ============================================================================

def reduce_single_interval_gap(raw_gap: str) -> tuple[str, list[tuple[int, str]]]:
    n = len(raw_gap)
    pref_f: list[tuple[int, int]] = [(0, 0)]
    a = d = 0
    for ch in raw_gap:
        if ch == "A":
            a = (a + 1) % 6
        elif ch == "B":
            d = (d + 1) % 3
        elif ch == "C":
            d = (d + 2) % 3
        else:
            raise AssertionError(f"Unexpected gap letter {ch}")
        pref_f.append((a, d))

    for r in range(6):
        for x in ("", "B", "BB", "C", "CC"):
            tgt = ("A" * r) + x
            if fiber_f(tgt) != pref_f[n]:
                continue
            T = len(tgt)
            dp = [[-2] * (n + 1) for _ in range(T + 1)]
            dp[0][0] = -1
            for t in range(T + 1):
                first_seen: dict[tuple[int, int], int] = {}
                for i in range(n + 1):
                    if dp[t][i] != -2 and pref_f[i] not in first_seen:
                        first_seen[pref_f[i]] = i
                    elif dp[t][i] == -2 and pref_f[i] in first_seen:
                        dp[t][i] = first_seen[pref_f[i]]
                if t < T:
                    tc = tgt[t]
                    for i in range(n):
                        if dp[t][i] != -2 and raw_gap[i] == tc and dp[t + 1][i + 1] == -2:
                            dp[t + 1][i + 1] = i
            if dp[T][n] != -2:
                kept_pos: list[int] = []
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
                erasures: list[tuple[int, str]] = []
                prev = 0
                for idx, pos in enumerate(kept_pos):
                    if pos > prev:
                        er = raw_gap[prev:pos]
                        assert fiber_f(er) == (0, 0)
                        erasures.append((idx, er))
                    prev = pos + 1
                if prev < n:
                    er = raw_gap[prev:n]
                    assert fiber_f(er) == (0, 0)
                    erasures.append((T, er))
                return (tgt, erasures)
    raise AssertionError("No neutral erasure gives a gap of the form A^r X in G30")


def verify_suite3_81M_single_interval(vb: dict, g30: list[str]) -> None:
    nxt, specs, has_out = vb["nxt"], vb["specs"], vb["has_out"]
    gf9 = [f9_id(g) for g in g30]
    gap = [g.count("A") % 2 for g in g30]

    def step_str(st: list[tuple[int, int, int, int]], pc: str) -> list[tuple[int, int, int, int]]:
        cur = {(u, de, f): pr for u, de, f, pr in st}
        for ch in pc:
            cid = CH_ID[ch]
            nd: dict[tuple[int, int, int], int] = {}
            for (u, de, f), pr in cur.items():
                v = nxt[u][cid]
                if v == -1:
                    continue
                for s_de, s_pr, s_w, _, _ in specs[v]:
                    nde = de + s_de
                    if -9 <= nde <= 12:
                        npr = -15 if pr + s_pr < -15 else pr + s_pr
                        if npr <= 18:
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

    half_s = [""] * 27000
    left_st: list[list[tuple[int, int, int, int]]] = [[] for _ in range(27000)]
    grp_ids: list[list[int]] = [[] for _ in range(18)]
    pos_in_grp = [0] * 27000
    act_u: set[int] = set()

    for i in range(30):
        s1 = step_str([(0, 0, 0, 0)], "M" + g30[i])
        for j in range(30):
            s2 = step_str(s1, "M" + g30[j])
            for k in range(30):
                hid = (i * 30 + j) * 30 + k
                half_s[hid] = "M" + g30[i] + "M" + g30[j] + "M" + g30[k]
                lst = step_str(s2, "M" + g30[k])
                left_st[hid] = lst
                for u, _, _, _ in lst:
                    act_u.add(u)
                f = 3 * ((gf9[i] // 3 + gf9[j] // 3 + gf9[k] // 3) % 3) + ((gf9[i] % 3 + gf9[j] % 3 + gf9[k] % 3) % 3)
                ap = (gap[i] + gap[j] + gap[k]) % 2
                grp = 2 * f + ap
                pos_in_grp[hid] = len(grp_ids[grp])
                grp_ids[grp].append(hid)

    u_list = sorted(act_u)
    u_dense = {u: idx for idx, u in enumerate(u_list)}
    NU = len(u_list)
    assert NU == 323

    rem_specs: dict[str, list[tuple[int, int, int, int]]] = {}
    max_rem_len = 0
    chs = ("A", "B", "C", "M")

    def dfs_rem(uid: int, u: int, s: str) -> None:
        nonlocal max_rem_len
        for c in range(4):
            v = nxt[u][c]
            if v == -1:
                continue
            ns = s + chs[c]
            if specs[v]:
                if len(ns) > max_rem_len:
                    max_rem_len = len(ns)
                lst_r = rem_specs.setdefault(ns, [])
                for s_de, s_pr, s_w, _, _ in specs[v]:
                    lst_r.append((uid, s_de, s_pr, s_w))
            dfs_rem(uid, v, ns)

    for uid, u0 in enumerate(u_list):
        if u0 != 0:
            dfs_rem(uid, u0, "")

    NST = NU * 22 * 2 * 12

    def st_idx(uid: int, de: int, wf: int, pidx: int) -> int:
        return ((uid * 22 + (de + 9)) * 2 + wf) * 12 + pidx

    win_m = [[0] * NST for _ in range(36)]
    uid0 = u_dense.get(0, -1)

    def build_sp_tail(rs: str, tail_init: list[list[tuple[int, int, int]]] | None = None) -> list[list[tuple[int, int, int]]]:
        R = len(rs)
        cids = [CH_ID[c] for c in rs]
        if tail_init is None:
            sp_tail: list[list[tuple[int, int, int]]] = [[] for _ in range(R + 1)]
            sp_tail[R].append((0, 0, 0))
            start_p = R - 1
        else:
            prefix_len = R - (len(tail_init) - 1)
            sp_tail = [[] for _ in range(prefix_len)] + tail_init
            start_p = prefix_len - 1
        for p in range(start_p, -1, -1):
            bp0 = [INF] * 24
            bp1 = [INF] * 24
            u = 0
            for q in range(p, R):
                u = nxt[u][cids[q]]
                if u == -1:
                    break
                sp_u = specs[u]
                tq = sp_tail[q + 1]
                if not sp_u or not tq:
                    continue
                for s_de, s_pr, s_w, _, _ in sp_u:
                    for td, tf, tv in tq:
                        nd = td + s_de
                        if -10 <= nd <= 13:
                            nv = -15 if s_pr + tv < -15 else s_pr + tv
                            if nv <= 18:
                                di = nd + 10
                                if (tf | s_w) == 0:
                                    if nv < bp0[di]:
                                        bp0[di] = nv
                                else:
                                    if nv < bp1[di]:
                                        bp1[di] = nv
            row_p: list[tuple[int, int, int]] = []
            for di in range(24):
                if bp0[di] < INF:
                    row_p.append((di - 10, 0, bp0[di]))
                if bp1[di] < INF:
                    row_p.append((di - 10, 1, bp1[di]))
            sp_tail[p] = row_p
        return sp_tail

    tail_900 = [build_sp_tail("M" + g30[j] + "M" + g30[k]) for j in range(30) for k in range(30)]

    for rgrp in range(18):
        apR = rgrp % 2
        rids = grp_ids[rgrp]
        wm0 = win_m[2 * rgrp]
        wm1 = win_m[2 * rgrp + 1]
        for ri, rid in enumerate(rids):
            rs = half_s[rid]
            R = len(rs)
            sp_tail = build_sp_tail(rs, tail_900[rid % 900])

            bit = 1 << ri

            def rec(uid: int, r_de: int, r_f: int, r_pr: int) -> None:
                de_l = 3 - r_de
                if de_l < -9 or de_l > 12:
                    return
                base = (uid * 22 + (de_l + 9)) * 24
                cap0 = 3 * apR
                ml0 = 18 if cap0 - r_pr > 18 else cap0 - r_pr
                if ml0 >= -15:
                    p0 = (ml0 + 15) // 3
                    wm0[base + 12 + p0] |= bit
                    if r_f == 1:
                        wm0[base + p0] |= bit
                cap1 = 3 * (1 - apR)
                ml1 = 18 if cap1 - r_pr > 18 else cap1 - r_pr
                if ml1 >= -15:
                    p1 = (ml1 + 15) // 3
                    wm1[base + 12 + p1] |= bit
                    if r_f == 1:
                        wm1[base + p1] |= bit

            if uid0 != -1:
                for td, tf, tv in sp_tail[0]:
                    rec(uid0, td, tf, tv)

            lim_q = R if R < max_rem_len else max_rem_len
            for q in range(lim_q):
                tq = sp_tail[q + 1]
                if not tq:
                    continue
                rlist = rem_specs.get(rs[: q + 1])
                if not rlist:
                    continue
                for r_uid, r_de, r_pr, r_w in rlist:
                    for td, tf, tv in tq:
                        nd = td + r_de
                        if -10 <= nd <= 13:
                            nv = -15 if r_pr + tv < -15 else r_pr + tv
                            if nv <= 18:
                                rec(r_uid, nd, tf | r_w, nv)

        for wm in (wm0, wm1):
            for base in range(0, NST, 12):
                acc = wm[base + 11]
                for p in range(10, -1, -1):
                    acc |= wm[base + p]
                    wm[base + p] = acc

    left_win = [[0, 0] for _ in range(27000)]
    pass_seam0 = 0
    miss_seam0: list[tuple[int, int]] = []
    for lgrp in range(18):
        fL, apL = divmod(lgrp, 2)
        fR = 3 * ((3 - fL // 3) % 3) + ((3 - fL % 3) % 3)
        for apR in (0, 1):
            rgrp = 2 * fR + apR
            rids = grp_ids[rgrp]
            NR = len(rids)
            full_mask = (1 << NR) - 1
            wm = win_m[2 * rgrp + apL]
            for lid in grp_ids[lgrp]:
                m = 0
                for u, de, wf, pr in left_st[lid]:
                    m |= wm[st_idx(u_dense[u], de, wf, (pr + 15) // 3)]
                left_win[lid][apR] = m
                pass_seam0 += m.bit_count()
                bad = full_mask ^ m
                while bad:
                    lsb = bad & -bad
                    miss_seam0.append((lid, rids[lsb.bit_length() - 1]))
                    bad ^= lsb

    pass_mark_rot = pass_intragap = 0
    for lid, rid in miss_seam0:
        g = (lid // 900, (lid // 30) % 30, lid % 30, rid // 900, (rid // 30) % 30, rid % 30)
        rot_ok = False
        for s in range(1, 6):
            nl = (g[s] * 30 + g[(s + 1) % 6]) * 30 + g[(s + 2) % 6]
            nr = (g[(s + 3) % 6] * 30 + g[(s + 4) % 6]) * 30 + g[(s + 5) % 6]
            apR = (gap[g[(s + 3) % 6]] + gap[g[(s + 4) % 6]] + gap[g[(s + 5) % 6]]) % 2
            if (left_win[nl][apR] >> pos_in_grp[nr]) & 1:
                rot_ok = True
                break
        if rot_ok:
            pass_mark_rot += 1
        else:
            cap = 3 * (sum(gap[x] for x in g) % 2)
            c = "".join("M" + g30[x] for x in g)
            assert solve_circle_bool(vb, c, cap)
            pass_intragap += 1

    assert (pass_seam0, pass_mark_rot, pass_intragap) == (80169764, 839823, 781)
    assert pass_seam0 + pass_mark_rot + pass_intragap == 81010368

    for raw_t, exp_r in (("BCAAAAAABACABBBB", "AAB"), ("AAAAABACAAAACCCCC", "AAAACC")):
        red_t, ers_t = reduce_single_interval_gap(raw_t)
        assert red_t == exp_r and fiber_f(red_t) == fiber_f(raw_t)
        by_c: dict[int, str] = {}
        for ci, zs in ers_t:
            assert fiber_f(zs) == (0, 0)
            by_c[ci] = by_c.get(ci, "") + zs
        rec_t = "".join(by_c.get(i, "") + (red_t[i] if i < len(red_t) else "") for i in range(len(red_t) + 1))
        assert rec_t == raw_t

    print(
        "[Suite 3 PASS] Exhaustive 81,010,368-core single-interval six-mark theorem verified:\n"
        "  - Seam 0 open-seam bitset: 80,169,764 | Mark-origin rotation: 839,823 | Intra-gap origin: 781\n"
        "  - Total certified: 81,010,368 / 81,010,368 (0 failures), plus raw F=(0,0) gap reduction"
    )


# ============================================================================
# Suite 4: Exhaustive 873,600-Core Separated Weak Odd-Factor Theorem
# ============================================================================

def verify_suite4_separated_weak_factors(vb: dict, g30: list[str]) -> None:
    g30_nonh = [g for g in g30 if f9_id(g) != 0]
    w10 = sorted(
        {
            "".join(p)
            for p in permutations("AAABC")
            if abs(p.index("B") - p.index("C")) - 1 in (1, 2)
        }
    )
    assert len(w10) == 10 and len(g30_nonh) == 28

    bw: list[list[dict[tuple[int, ...], list[str]]]] = [[{} for _ in range(9)] for _ in range(7)]
    for m1 in range(7):
        for m2 in range(7 - m1):
            ms = m1 + m2
            p1, p2 = "M" * m1, "M" * m2
            for w in w10:
                pw = p1 + w + p2
                for u in g30_nonh:
                    h = pw + u
                    r = compute_menu(vb, h)
                    pf = tuple(
                        val for d in range(-1, 5) for val in r[d - MENU_MIN_D]
                    ) + ((3 + u.count("A")) % 2,)
                    bw[ms][f9_id(u)].setdefault(pf, []).append(h)

    wk_closed = wk_open = 0
    for ms in range(7):
        nms = 6 - ms
        for f in range(1, 9):
            nf = 3 * ((3 - f // 3) % 3) + ((3 - f % 3) % 3)
            for pfL, vL in bw[ms][f].items():
                for pfR, vR in bw[nms][nf].items():
                    cap = 3 * ((pfL[12] + pfR[12]) % 2)
                    ok = False
                    for dL in range(-1, 5):
                        dR = 3 - dL
                        l0, l1 = pfL[(dL + 1) * 2], pfL[(dL + 1) * 2 + 1]
                        r0, r1 = pfR[(dR + 1) * 2], pfR[(dR + 1) * 2 + 1]
                        if min(l1 + min(r0, r1), min(l0, l1) + r1) <= cap:
                            ok = True
                            break
                    if ok:
                        wk_closed += len(vL) * len(vR)
                    else:
                        for sL in vL:
                            for sR in vR:
                                assert solve_circle_bool(vb, sL + sR, cap)
                                wk_open += 1
    assert (wk_closed, wk_open, wk_closed + wk_open) == (790648, 82952, 873600)
    print(
        "[Suite 4 PASS] Exhaustive 873,600-core separated weak odd-factor theorem verified:\n"
        "  - 10 weak AAABC factors x 10 weak AAABC factors x 104 non-H G_30 pairs x 84 mark placements\n"
        "  - Closed half-seams: 790,648 | Open/rotated mark seams: 82,952 | Total: 873,600 / 873,600"
    )


# ============================================================================
# Suite 5: End-to-End Physical S_N Lifting Replays Across All Structural Regimes
# ============================================================================

def build_neutral_loop_chart(vb: dict, z: str):
    assert fiber_f(z) == (0, 0)
    if not z:
        return ([], 0, [], [])
    um = vb["unmarked_lift"]
    qz = word_q(z)
    if (z, qz) in um:
        return um[(z, qz)]
    for p in range(1, len(z)):
        a, b = z[:p], z[p:]
        if fiber_f(a) == (0, 0) and (a, word_q(a)) in um:
            jt = join_two(um[(a, word_q(a))], build_neutral_loop_chart(vb, b))
            assert verify_chart_191(jt) <= 0
            return jt
    raise AssertionError(f"Unfactorable neutral loop {z}")


def verify_lifted_physical_board(vb: dict, core: str, neutral_ins: list[tuple[int, str]]) -> int:
    fa, fd = fiber_f(core)
    assert fa in (0, 3) and fd == 0 and core.count("M") == 6
    na_core = core.count("A")
    cap = 3 * (na_core % 2)
    rot_sites_core, tiles_spec = reconstruct_circle_partition(vb, core, cap)
    L = len(core)

    ins_by_letter: dict[int, str] = {}
    for idx, z in neutral_ins:
        assert 0 <= idx < L and fiber_f(z) == (0, 0)
        ins_by_letter[idx] = ins_by_letter.get(idx, "") + z

    rot_let = acc_s = 0
    while rot_let < L and acc_s != rot_sites_core:
        acc_s += LETTER_W[core[rot_let]]
        rot_let += 1
    assert acc_s == rot_sites_core

    lifted_tiles = []
    raw_parts: list[str] = []
    cur_let = 0
    for tw, fc in tiles_spec:
        if tw == "MMM" and fc["e"] in (0, 3):
            sub_e = fc["e"] // 3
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
        tile_ins = []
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
        lifted_tiles.append(insert_many_191(fc["ch"], tile_ins))
    assert cur_let == L

    raw_rot = "".join(raw_parts)
    N = word_w(raw_rot)
    b = word_q(raw_rot) + 3
    assert b % 3 == 0 and (N - b) % 3 == 0
    moves = compose_circle_191(N, b, lifted_tiles)
    sig_raw = perm_word(raw_rot)
    board = [(x + b) % N for x in sig_raw]
    assert apply_circ(board, moves) == list(range(N))
    J = len(moves)
    assert raw_rot.count("A") % 2 == na_core % 2
    assert 3 * J - b * (N - b) <= cap and J <= cap_b_n(N)
    return N


def verify_suite5_physical_replays(vb: dict) -> None:
    cases = [
        ("MMBMAABMMCMAAAABB", [(0, "BBB"), (4, "AAAAABAC"), (9, "BCBC")]),
        ("MAMMABMMAMAAABB", [(1, "BBCC"), (5, "AAAAAA"), (10, "BBBCCC")]),
        ("MAMAMBMAMAMAABB", [(0, "AAAAABAC"), (6, "BC"), (11, "CB")]),
        ("MBMMAABMCMMAAAABB", [(2, "AAAAABACBBB"), (8, "BBCC")]),
        ("MAMAMMABMACMAA", [(0, "BBB"), (3, "BCBC"), (7, "AAAAABAC"), (12, "AAAAAA")]),
        ("MMAAMMBBMABMAAA", [(2, "AAAAABAC"), (6, "CCC"), (10, "BC")]),
        ("MAAMMMABMACMAA", [(1, "BBCC"), (5, "AAAAAA"), (9, "AAAAABAC")]),
        ("MBMCMBBMCMBMB", [(1, "BBB"), (5, "BBCC"), (10, "AAAAABAC")]),
        ("MAAMBMAAMBMAAMB", [(0, "AAAAAA"), (5, "AAAAABAC"), (10, "BBCC")]),
        ("MBMAMBMBMAAAAMA", [(2, "BBB"), (8, "AAAAABAC"), (13, "BCBC")]),
        ("MAMAAMCCMABMAAMCC", [(0, "BC"), (6, "AAAAABAC"), (12, "BBB")]),
        ("MBAACAMMBMACABAMMBB", [(1, "BBB"), (7, "AAAAABAC"), (11, "BBCC")]),
        ("MABACAMABMACAABMMMAAAAABB", [(0, "AAAAAA"), (6, "BCBC"), (13, "AAAAABAC")]),
        ("MMBACAAMAAACMMCAABAMAAAB", [(2, "BBBCCC"), (9, "AAAAABAC"), (17, "BC")]),
        ("AABACMMMBBAACABMMMB", [(4, "AAAAABACAAAAAA"), (11, "BBCC"), (16, "CB")]),
        ("MAMAMMBMCMA", [(0, "AAAAABAC"), (8, "BBB")]),
        ("MBAACAMMABMACABAMMAABB", [(3, "BBCC"), (10, "AAAAABAC")]),
    ]
    total_replayed = max_sites = 0
    for core, ins in cases:
        max_sites = max(max_sites, verify_lifted_physical_board(vb, core, ins))
        verify_lifted_physical_board(vb, core, [])
        total_replayed += 2

    # Paired strong + weak odd-factor insertion (AABCA @ -3 + ABACA @ +3 = 0):
    core = "MAMAMBMAMAMAABB"
    _, tiles_sp = reconstruct_circle_partition(vb, core, 0)
    strong_odd = vb["unmarked_lift"][("AABCA", 6)]
    weak_odd = vb["unmarked_lift"][("ABACA", 6)]
    assert verify_chart_191(strong_odd) == -3 and verify_chart_191(weak_odd) == 3
    lifted = []
    raw_parts = []
    for ti, (tw, fc) in enumerate(tiles_sp):
        if ti == 0:
            raw_parts.append("AABCA" + tw)
            lifted.append(strong_odd)
            lifted.append(fc["ch"])
        elif ti == 1:
            raw_parts.append("ABACA" + tw)
            lifted.append(weak_odd)
            lifted.append(fc["ch"])
        else:
            raw_parts.append(tw)
            lifted.append(fc["ch"])
    raw = "".join(raw_parts)
    N, b = word_w(raw), word_q(raw) + 3
    moves = compose_circle_191(N, b, lifted)
    sig = perm_word(raw)
    assert apply_circ([(x + b) % N for x in sig], moves) == list(range(N))
    assert 3 * len(moves) - b * (N - b) <= 0 and len(moves) <= cap_b_n(N)
    total_replayed += 1
    max_sites = max(max_sites, N)

    print(
        f"[Suite 5 PASS] {total_replayed} end-to-end physical S_N boards (up to N={max_sites}) "
        "sorted within B_N & parent allowance."
    )


def main() -> None:
    if not __debug__:
        raise RuntimeError("Run without -O so assertion checks remain active.")
    t0 = time.perf_counter()
    print("=== AGY-24 Standalone Python Verifier ===")
    vb = build_verified_bank()
    print(f"[Seed Bank PASS] 277 canonical dihedral_4 seeds -> {len(vb['guarded'])} verified boundary-protected (191) charts.")
    g30 = [("A" * r) + x for r in range(6) for x in ("", "B", "BB", "C", "CC")]
    verify_suite1_1108_obstructions(vb)
    verify_suite2_opposite_edges(vb, g30)
    verify_suite3_81M_single_interval(vb, g30)
    verify_suite4_separated_weak_factors(vb, g30)
    verify_suite5_physical_replays(vb)
    dt = time.perf_counter() - t0
    print(f"=== ALL 5 AGY-24 SUITES PASSED CLEANLY in {dt:.2f}s ===")


if __name__ == "__main__":
    main()
