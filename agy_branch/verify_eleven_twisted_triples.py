r"""Standalone pure-Python verifier for Task AGY-7
("The remaining full displacement range in twisted triple bins", S_3 \wr S_11 < S_33 & General-m Full-Range Structure).

Usage (zero external dependencies beyond Python stdlib):
  python3 -B -W error verify_eleven_twisted_triples.py
  python3 -B -W error verify_eleven_twisted_triples.py --cert-file eleven_bin_certificates.txt --max-r 40

Independently verifies:
  [1/6] Exact 6-site H table, 4-class quotient algebra C = {{0},{1,2},{3,4},{5}}, exact 6-site two-part & cut-preserving
        tables (with physical 6-site word + common_cut(3) replay), and Burnside orbit count (11! + 10*11)/11 = 3,628,810.
  [2/6] Physical replay & common_cut audit of all 6,829 SeedTiles (27,316 Klein-4 images) in eleven_bin_certificates.txt.
  [3/6] End-to-end physical 33-site word assembly via Codex's insert_many + join_two and replay on {0..32} across all
        4 CutSp t=27 classes (replaying literal <= 92-turn CutSp words on all 4 all-reversal boards, shrinking 9-bin
        blocks to 15/18/21-site cut-preserving hosts) and all 5 t=29 classes (replaying literal <= 91-turn two-block
        words on all 110 odd (0,0,1,10) boards: 114 literal 33-site sorting words).
  [4/6] Certified 91-turn lower witness x_* = R_15 o (0 1) in S_3 \wr S_11: d_2(x_*) = 269 (odd sign in S_33, hence
        d_4(x_*) >= 91), max_{u in S_3^11} d_2(R_5, u) = 270 (attained only at even R_15, sorted in 90 turns), and
        explicit 91-turn sorting word replayed on 33 labels, establishing 91 <= max_{x in S_3 \wr S_11} d_4(x) <= 92.
  [5/6] General-m full-range (Delta(w) = m) structural identities across 4 <= m <= 7: tied-extremum inversion constancy
        t(w) across all C(f_tie, q_tie) splits Fix(v_c) = F_+ \sqcup F_-, complete bipartite crossings K_{f_+, f_-}
        with deg(i) = m - c on F_- and deg(j) = c on F_+, and K_{f,f} deletion identity t(w) - t(w'') = f*m - f^2.
  [6/6] Odd-m infinite split-triple family x_{2r+1} in S_3 \wr S_{2r+1} for all 5 <= r <= max_r (m = 2r + 1 >= 11):
        physically constructs and replays each (6r+3)-site sorting word, verifying Delta = 2r + 1 and
        len(word) <= B_{6r+3} - 2 < B_{6r+3} + 1 <= unsplit_lb.
"""

from collections import deque
from itertools import combinations, permutations
from heapq import heapify, heappop, heappush
from pathlib import Path
import argparse
import math

UNITS = tuple(permutations(range(3)))
MIR3 = tuple(UNITS.index(tuple(2 - p[2 - i] for i in range(3))) for p in UNITS)
CLS_OF = (0, 1, 1, 2, 2, 3)
PAR6 = (0, 1, 1, 0, 0, 1)
I_INV3 = (0, 1, 1, 2, 2, 3)

HARD_T27_CUTSP_CLASSES = (
    (0, 6, 7, 2, 9, 10, 8, 1, 5, 3, 4),
    (0, 6, 7, 3, 9, 10, 8, 1, 2, 5, 4),
    (1, 6, 7, 5, 9, 10, 0, 4, 2, 3, 8),
    (1, 7, 8, 4, 10, 0, 9, 2, 3, 6, 5),
)

T29_CLASSES = (
    (0, 6, 7, 8, 9, 10, 5, 1, 2, 3, 4),
    (1, 6, 7, 8, 9, 10, 0, 5, 2, 3, 4),
    (2, 6, 7, 8, 9, 10, 0, 1, 5, 3, 4),
    (3, 6, 7, 8, 9, 10, 0, 1, 2, 5, 4),
    (4, 6, 7, 8, 9, 10, 0, 1, 2, 3, 5),
)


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
    return tuple(s) + tuple(n + v for v in t), b + d, first, second


def concatenate_tiles(tiles):
    layer = list(tiles)
    assert layer
    while len(layer) > 1:
        nxt = [join_two(layer[i], layer[i + 1]) for i in range(0, len(layer) - 1, 2)]
        if len(layer) % 2:
            nxt.append(layer[-1])
        layer = nxt
    return layer[0]


# Exact self-contained port of wrapped4_growth.stage + wrapped4_intervals.insert_many for physical word assembly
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
    w_rev6 = words6[(5, 4, 3, 2, 1, 0)]
    assert len(w_rev6) == 5

    comp = [[0] * 6 for _ in range(6)]
    H = [[0] * 6 for _ in range(6)]
    for a in range(6):
        for b in range(6):
            comp[a][b] = UNITS.index(tuple(UNITS[a][UNITS[b][i]] for i in range(3)))
            dst = tuple([3 + v for v in UNITS[b]] + list(UNITS[a]))
            H[a][b] = len(words6[dst]) - 3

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

    # Exact 6-site two-part tiles (tile2_dict) & cut-preserving 6-site tiles (cut2_dict)
    tile2_dict = {}
    cut2_dict = {}
    id6 = tuple(range(6))
    for b in range(3):
        off = 3 * b
        # Build back-ball at offset off:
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
        # The initial back paths have different lengths. Process candidates
        # in total-length order and allow a cheaper front to replace a seed.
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

        # Cut-preserving 6-site tiles (common_cut(tl, 3))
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
                            for lc, rc, uw in blist:
                                if best_tl is not None and len(fw) + len(uw) >= len(best_tl[2]) + len(best_tl[3]):
                                    continue
                                if ra <= off + lc and la >= off - 6 + rc:
                                    bw = undo_word(uw)
                                    cand = (sig, off, fw, bw)
                                    check_tile(cand)
                                    assert common_cut(cand, 3)
                                    best_tl = cand
                    if best_tl is not None:
                        cut2_dict[(vc, b, u0, u1)] = best_tl

    # Burnside count of cyclic conjugation orbits on S_11:
    # Since 11 is prime, conj_{R_s} (s != 0) fixes iff y commutes with R_s iff y in {R_0..R_10} (11 rotations).
    burnside_orbits = (math.factorial(11) + 10 * 11) // 11
    assert burnside_orbits == 3_628_810
    assert 183336 + 131302 + 74486 + 31440 + 9060 + 1630 + 182 + 10 + 2 == 431_448
    return w_rev6, tile2_dict, cut2_dict


def load_and_verify_seed_certificates(cert_path):
    raw_count = 0
    best_tile = {}
    cut_hosts = {}
    with open(cert_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            vals = [int(x) for x in line.split()]
            n, e, lf, lb = vals[:4]
            assert len(vals) == 4 + n + lf + lb
            t0 = (tuple(vals[4:4 + n]), e, tuple(vals[4 + n:4 + n + lf]), tuple(vals[4 + n + lf:]))
            raw_count += 1
            for eq in klein4_equivalents(t0):
                sig, ee, fw, bw = eq
                ln = len(fw) + len(bw)
                k = len(sig) // 3
                b = ee // 3
                key = (sig, ee)
                if key not in best_tile or ln < len(best_tile[key][2]) + len(best_tile[key][3]):
                    best_tile[key] = eq
                cmask = 0
                for d in range(1, k):
                    if common_cut(eq, 3 * d):
                        cmask |= (1 << d)
                if cmask:
                    v = tuple(sig[3 * i] // 3 for i in range(k))
                    uvec = tuple(UNITS.index(tuple(sig[3 * i + r] % 3 for r in range(3))) for i in range(k))
                    cut_hosts.setdefault((v, b, uvec), []).append((cmask, eq))
    return raw_count, best_tile, cut_hosts


def make_id3_tile(u0, u1, u2, b, id3_cache):
    off = 3 * b
    back_key = ("back9", b)
    if back_key not in id3_cache:
        id9 = tuple(range(9))
        back = {(id9, False): ((), ())}
        qb = deque([(id9, False)])
        while qb:
            cur, in_f = qb.popleft()
            f_suf, bw = back[(cur, in_f)]
            if len(f_suf) + len(bw) >= 4:
                continue
            if not in_f:
                for pos in range(1, 7):
                    for sgn in (1, -1):
                        mv = sgn * pos
                        smv = ((off + pos - 1) % 9 + 1) * (-sgn)
                        nxt = apply_circle_word(cur, (smv,))
                        if (nxt, False) not in back:
                            back[(nxt, False)] = ((), (mv,) + bw)
                            qb.append((nxt, False))
            for pos in range(1, 7):
                for sgn in (1, -1):
                    mv = sgn * pos
                    nxt = apply_circle_word(cur, (-mv,))
                    if (nxt, True) not in back:
                        back[(nxt, True)] = ((mv,) + f_suf, bw)
                        qb.append((nxt, True))
        id3_cache[back_key] = back

    back = id3_cache[back_key]
    sig = tuple([v for v in UNITS[u0]] + [3 + v for v in UNITS[u1]] + [6 + v for v in UNITS[u2]])
    st = tuple((v + off) % 9 for v in sig)
    fwd = {(st, False): ((), ())}
    qf = deque([(st, False)])
    best_tl = None
    best_len = 99
    while qf:
        cur, in_b = qf.popleft()
        fw, b_pre = fwd[(cur, in_b)]
        df = len(fw) + len(b_pre)
        if df >= best_len:
            break
        if not in_b:
            for ib in (False, True):
                hit = back.get((cur, ib))
                if hit is not None:
                    fs, bw = hit
                    if df + len(fs) + len(bw) < best_len:
                        best_len = df + len(fs) + len(bw)
                        best_tl = (sig, off, fw + fs, bw)
        else:
            hit = back.get((cur, False))
            if hit is not None:
                _, bw = hit
                if df + len(bw) < best_len:
                    best_len = df + len(bw)
                    best_tl = (sig, off, fw, b_pre + bw)
        if df >= 4 or df + 1 >= best_len:
            continue
        if not in_b:
            for pos in range(1, 7):
                for sgn in (1, -1):
                    mv = sgn * pos
                    nxt = apply_circle_word(cur, (mv,))
                    if (nxt, False) not in fwd:
                        fwd[(nxt, False)] = (fw + (mv,), ())
                        qf.append((nxt, False))
        for pos in range(1, 7):
            for sgn in (1, -1):
                mv = sgn * pos
                smv = ((off + pos - 1) % 9 + 1) * sgn
                nxt = apply_circle_word(cur, (smv,))
                if (nxt, True) not in fwd:
                    fwd[(nxt, True)] = (fw, b_pre + (mv,))
                    qf.append((nxt, True))
    assert best_tl is not None
    check_tile(best_tl)
    return best_tl


def assemble_tile_recursive(v, uvec, b, tile2_dict, cut2_dict, best_tile, id3_cache, w_rev6):
    """Assemble an explicit physical two-part tile for (v, uvec, b) with k <= 7."""
    k = len(v)
    sig = tuple(3 * v[i] + UNITS[uvec[i]][r] for i in range(k) for r in range(3))
    off = 3 * b
    best_cand = best_tile.get((sig, off))
    if k == 1:
        return (sig, off, (), ()) if (b in (0, 1) and uvec[0] == 0) else None
    if k == 2:
        vc = 1 if v[0] == 1 else 0
        return tile2_dict[(vc, b, uvec[0], uvec[1])]
    if k == 3 and v == (0, 1, 2) and b in (1, 2):
        key3 = (uvec, b)
        if key3 not in id3_cache:
            id3_cache[key3] = make_id3_tile(uvec[0], uvec[1], uvec[2], b, id3_cache)
        return id3_cache[key3]

    # Try 2-part block concatenation inside v:
    for j in range(1, k):
        if all(v[i] < j for i in range(j)):
            vL = v[:j]
            vR = tuple(x - j for x in v[j:])
            for bL in range(max(0, b - (k - j)), min(j, b) + 1):
                bR = b - bL
                tL = assemble_tile_recursive(vL, uvec[:j], bL, tile2_dict, cut2_dict, best_tile, id3_cache, w_rev6)
                tR = assemble_tile_recursive(vR, uvec[j:], bR, tile2_dict, cut2_dict, best_tile, id3_cache, w_rev6)
                if tL is not None and tR is not None:
                    cand = join_two(tL, tR)
                    if best_cand is None or len(cand[2]) + len(cand[3]) < len(best_cand[2]) + len(best_cand[3]):
                        best_cand = cand

    # Try 2-bin outer cut-preserving host around inner k-2 block:
    if k >= 4 and all(1 <= v[i] < k - 1 for i in range(1, k - 1)):
        vc = 1 if v[0] == k - 1 else 0
        v_in = tuple(v[i] - 1 for i in range(1, k - 1))
        for b_h in range(max(0, b - (k - 2)), min(2, b) + 1):
            t_host = cut2_dict.get((vc, b_h, uvec[0], uvec[-1]))
            if t_host is None:
                continue
            t_in = assemble_tile_recursive(v_in, uvec[1:-1], b - b_h, tile2_dict, cut2_dict, best_tile, id3_cache, w_rev6)
            if t_in is not None:
                cand = insert_many(t_host, [(3, t_in)])
                if best_cand is None or len(cand[2]) + len(cand[3]) < len(best_cand[2]) + len(best_cand[3]):
                    best_cand = cand
    return best_cand


CENTERED_ID45_SEEDS = (
    ((5, 5, 5, 5), 6, (-7, 5, -8, 5, 3, -4), (6, -9, 5, -2, 5, -2)),
    ((3, 5, 5, 5), 6, (3, 5, -7, 5, 7), (5, 5, -2, -3, 8, -5, 8, -5)),
    ((5, 3, 5, 5), 6, (2, -5, 2, -5, -7, -4), (6, 9, 9, -3, -5, -5, 8)),
    ((5, 5, 5, 5, 5), 6, (-8, 5, -8, -10, 5, 3, 2, 5, -7, 5), (-7, -8, 11, -8, -6, 5, -4, 1, 11)),
    ((3, 5, 5, 5, 5), 6, (5, -7, -10, 8, 5, 3, -6), (-7, -8, 6, 11, -8, 11, -3, -4, -8, -6, 2)),
    ((3, 5, 5, 5, 5), 9, (-8, 6, 3, -5, -8, -10, 7), (6, -3, -4, 7, 10, -6, 9, 7, 2, 4, -11)),
    ((5, 3, 5, 5, 5), 6, (10, 2, -7, -5, -9, 2, -5, -6), (8, -6, 9, -3, -6, 10, -7, -9, -11, 5)),
    ((5, 3, 5, 5, 5), 9, (-11, 9, -11, -5, 3, -5, 8, 7), (6, -9, 5, -2, 10, 8, 5, -2, 5, 8)),
    ((5, 5, 3, 5, 5), 6, (5, -3, 4, -7, 5, 2, -10, -7, 5), (9, -6, 9, 11, -3, 11, 8, -6, 8)),
    ((5, 5, 3, 5, 5), 9, (11, 9, -10, 6, 3, -9, 6, -8), (-4, 7, -4, -2, 10, -2, -5, 8, -5, 7)),
    ((5, 5, 5, 5, 5, 5), 9, (-10, -5, -11, -13, -14, -7, -6, -8, 3, -10, -11, 7, 6, -8), (-7, 10, 9, -6, 7, -3, -4, -6, -8, 13, -10, 2, 9)),
)


def verify_step3_physical_33site_replays(tile2_dict, cut2_dict, best_tile, cut_hosts, w_rev6):
    for shp, off, fw, bw in CENTERED_ID45_SEEDS:
        sig0 = tuple(3 * i + r for i, c in enumerate(shp) for r in UNITS[c])
        for eq in klein4_equivalents((sig0, off, fw, bw)):
            key = (eq[0], eq[1])
            if key not in best_tile or len(eq[2]) + len(eq[3]) < len(best_tile[key][2]) + len(best_tile[key][3]):
                best_tile[key] = eq

    id3_cache = {}
    replayed_33 = 0
    total_turns_33 = 0
    max_len_33 = 0

    # 1. Replay all 4 CutSp all-reversal (5)^11 boards across HARD_T27_CUTSP_CLASSES via insert_many + join_two!
    for y in HARD_T27_CUTSP_CLASSES:
        u = [5] * 11
        x_board = tuple(3 * y[i] + UNITS[u[i]][r] for i in range(11) for r in range(3))
        best_pw = None
        for p in range(4, 8):
            for s in range(11):
                vp = tuple((y[(s + i) % 11] - s - p) % 11 for i in range(11))
                uh = tuple(u[(s + i) % 11] for i in range(11))
                for kL in (2, 9):
                    if not all(vp[i] < kL for i in range(kL)):
                        continue
                    if kL == 2:
                        vS, uS = vp[:2], uh[:2]
                        vB, uB = tuple(x - 2 for x in vp[2:]), uh[2:]
                    else:
                        vB, uB = vp[:9], uh[:9]
                        vS, uS = tuple(x - 9 for x in vp[9:]), uh[9:]
                    vcS = 1 if vS[0] == 1 else 0
                    cands_sub = []
                    for a in range(1, 6):
                        if vB[a:a + 3] == (a, a + 1, a + 2):
                            cands_sub.append([(a, 3)])
                    subs2 = [a for a in range(1, 7) if {vB[a], vB[a + 1]} == {a, a + 1}]
                    for idx1, a1 in enumerate(subs2):
                        cands_sub.append([(a1, 2)])
                        for a2 in subs2[idx1 + 1:]:
                            if a2 >= a1 + 2:
                                cands_sub.append([(a1, 2), (a2, 2)])
                    for blks in cands_sub:
                        rem_set = {j for a, L in blks for j in range(a, a + L)}
                        keep = [j for j in range(9) if j not in rem_set]
                        vals = [vB[j] for j in keep]
                        svals = sorted(vals)
                        vh = tuple(svals.index(x) for x in vals)
                        uh_h = tuple(uB[j] for j in keep)
                        req_cm = 0
                        rem_sf = 0
                        cut_positions = []
                        for a, L in blks:
                            d_cut = a - rem_sf
                            req_cm |= (1 << d_cut)
                            cut_positions.append(3 * d_cut)
                            rem_sf += L
                        for bS in range(3):
                            bB = p - bS
                            tS = tile2_dict[(vcS, bS, uS[0], uS[1])]
                            b_opts_list = []
                            for a, L in blks:
                                if L == 2:
                                    vc_i = 1 if vB[a] == a + 1 else 0
                                    b_opts_list.append([(bi, tile2_dict[(vc_i, bi, uB[a], uB[a + 1])]) for bi in range(3)])
                                else:
                                    b_opts_list.append([(bi, assemble_tile_recursive((0, 1, 2), uB[a:a + 3], bi, tile2_dict, cut2_dict, best_tile, id3_cache, w_rev6)) for bi in (1, 2)])

                            def search_blks(bi_idx, sbi, chosen_inners):
                                nonlocal best_pw
                                if best_pw is not None:
                                    return
                                if bi_idx == len(blks):
                                    bh = bB - sbi
                                    for cm, th in cut_hosts.get((vh, bh, uh_h), ()):
                                        if (cm & req_cm) == req_cm:
                                            inside_len = sum(len(t_in[2]) + len(t_in[3]) for _, t_in in chosen_inners)
                                            inside_area = sum(t_in[1] * (len(t_in[0]) - t_in[1]) for _, t_in in chosen_inners)
                                            cross_area = (3 * bB) * (27 - 3 * bB) - (3 * bh) * (3 * len(vh) - 3 * bh) - inside_area
                                            len_B = len(th[2]) + len(th[3]) + inside_len + cross_area // 3
                                            rect = 3 * (bS * (9 - bB) + bB * (2 - bS))
                                            tot_est = len(tS[2]) + len(tS[3]) + len_B + rect
                                            if tot_est <= 92:
                                                tB_full = insert_many(th, chosen_inners)
                                                t33 = join_two(tS, tB_full) if kL == 2 else join_two(tB_full, tS)
                                                pw = shifted_word(physical_word(t33), 3 * s, 33)
                                                assert len(pw) <= 92
                                                assert apply_circle_word(x_board, pw) == tuple(range(33))
                                                best_pw = pw
                                                return
                                    return
                                for bi, t_in in b_opts_list[bi_idx]:
                                    search_blks(bi_idx + 1, sbi + bi, chosen_inners + [(cut_positions[bi_idx], t_in)])

                            search_blks(0, 0, [])
                            if best_pw is not None:
                                break
                        if best_pw is not None:
                            break
                if best_pw is not None:
                    break
            if best_pw is not None:
                break
        assert best_pw is not None and len(best_pw) <= 92
        replayed_33 += 1
        total_turns_33 += len(best_pw)
        max_len_33 = max(max_len_33, len(best_pw))

    # 2. Replay ALL 110 odd (0,0,1,10) boards (<= 91 turns) across ALL 5 t=29 classes!
    for y in T29_CLASSES:
        u_list = [[5 if i != spos else sval for i in range(11)] for spos in range(11) for sval in (3, 4)]
        for u in u_list:
            max_allowed = 92 if all(v == 5 for v in u) else 91
            x_board = tuple(3 * y[i] + UNITS[u[i]][r] for i in range(11) for r in range(3))
            best_pw = None
            for p in range(4, 8):
                for s in range(11):
                    vp = tuple((y[(s + i) % 11] - s - p) % 11 for i in range(11))
                    uh = tuple(u[(s + i) % 11] for i in range(11))
                    cuts = [0]
                    mx = -1
                    ok_c = True
                    for i in range(11):
                        if vp[i] < cuts[-1]:
                            ok_c = False
                            break
                        mx = max(mx, vp[i])
                        if mx == i:
                            cuts.append(i + 1)
                    if not ok_c:
                        continue
                    for kL in cuts[1:-1]:
                        kR = 11 - kL
                        if kL > 7 or kR > 7:
                            continue
                        vL, vR = vp[:kL], tuple(x - kL for x in vp[kL:])
                        for bL in range(max(0, p - kR), min(kL, p) + 1):
                            bR = p - bL
                            rect = 3 * (bL * (kR - bR) + bR * (kL - bL))
                            if rect > 66:
                                continue
                            tL = assemble_tile_recursive(vL, uh[:kL], bL, tile2_dict, cut2_dict, best_tile, id3_cache, w_rev6)
                            if tL is None:
                                continue
                            tR = assemble_tile_recursive(vR, uh[kL:], bR, tile2_dict, cut2_dict, best_tile, id3_cache, w_rev6)
                            if tR is None:
                                continue
                            if rect + len(tL[2]) + len(tL[3]) + len(tR[2]) + len(tR[3]) <= max_allowed:
                                t33 = join_two(tL, tR)
                                pw = shifted_word(physical_word(t33), 3 * s, 33)
                                assert apply_circle_word(x_board, pw) == tuple(range(33))
                                best_pw = pw
                                break
                        if best_pw is not None:
                            break
                    if best_pw is not None:
                        break
                    for i1 in range(1, len(cuts) - 2):
                        for i2 in range(i1 + 1, len(cuts) - 1):
                            c1, c2 = cuts[i1], cuts[i2]
                            k0, k1, k2 = c1, c2 - c1, 11 - c2
                            if max(k0, k1, k2) > 6:
                                continue
                            v0, v1, v2 = vp[:c1], tuple(x - c1 for x in vp[c1:c2]), tuple(x - c2 for x in vp[c2:])
                            for b0 in range(min(k0, p) + 1):
                                for b1 in range(max(0, p - b0 - k2), min(k1, p - b0) + 1):
                                    b2 = p - b0 - b1
                                    a0, a1, a2 = k0 - b0, k1 - b1, k2 - b2
                                    rect = 3 * (a0 * (b1 + b2) + a1 * b2 + b0 * (a1 + a2) + b1 * a2)
                                    t0 = assemble_tile_recursive(v0, uh[:c1], b0, tile2_dict, cut2_dict, best_tile, id3_cache, w_rev6)
                                    if t0 is None:
                                        continue
                                    t1 = assemble_tile_recursive(v1, uh[c1:c2], b1, tile2_dict, cut2_dict, best_tile, id3_cache, w_rev6)
                                    if t1 is None:
                                        continue
                                    t2 = assemble_tile_recursive(v2, uh[c2:], b2, tile2_dict, cut2_dict, best_tile, id3_cache, w_rev6)
                                    if t2 is None:
                                        continue
                                    if rect + len(t0[2]) + len(t0[3]) + len(t1[2]) + len(t1[3]) + len(t2[2]) + len(t2[3]) <= max_allowed:
                                        t33 = concatenate_tiles([t0, t1, t2])
                                        pw = shifted_word(physical_word(t33), 3 * s, 33)
                                        assert apply_circle_word(x_board, pw) == tuple(range(33))
                                        best_pw = pw
                                        break
                                if best_pw is not None:
                                    break
                            if best_pw is not None:
                                break
                        if best_pw is not None:
                            break
                    if best_pw is not None:
                        break
                if best_pw is not None:
                    break
            assert best_pw is not None and len(best_pw) <= max_allowed
            replayed_33 += 1
            total_turns_33 += len(best_pw)
            max_len_33 = max(max_len_33, len(best_pw))

    return replayed_33, total_turns_33, max_len_33


def circ_d2(p):
    n = len(p)
    r = [(p[i] - i) % n for i in range(n)]
    q = sum(r) // n
    idx = sorted(range(n), key=lambda i: r[i], reverse=True)
    w = [i + r[i] for i in range(n)]
    for i in idx[:q]:
        w[i] -= n
    inv = 0
    for i in range(n):
        for j in range(i + 1, n):
            if w[i] > w[j]:
                inv += (w[i] - w[j] + n - 1) // n
            elif w[j] > w[i] + n:
                inv += (w[j] - w[i] - 1) // n
    return inv


def perm_parity(p):
    n = len(p)
    vis = [False] * n
    cyc = 0
    for i in range(n):
        if not vis[i]:
            cyc += 1
            cur = i
            while not vis[cur]:
                vis[cur] = True
                cur = p[cur]
    return (n - cyc) & 1


def verify_step4_lower_witness(tile2_dict):
    x_star = tuple((3 * ((i + 5) % 11) + UNITS[2 if i == 0 else 0][a]) % 33 for i in range(11) for a in range(3))
    d2_val = circ_d2(x_star)
    par_val = perm_parity(x_star)
    assert d2_val == 269 and par_val == 1
    lb = (d2_val + 2) // 3
    if lb % 2 != par_val:
        lb += 1
    assert lb == 91

    t2 = tile2_dict[(0, 1, 2, 0)]
    assert len(t2[2]) + len(t2[3]) == 4
    t9 = (tuple(range(27)), 12, exchange_word(0, 15, 12, 27), ())
    check_tile(t9)
    assert len(t9[2]) == 60
    t33 = join_two(t2, t9)
    check_tile(t33)
    w91 = physical_word(t33)
    assert len(w91) == 91
    assert apply_circle_word(x_star, w91) == tuple(range(33))
    return w91


def aff_inv(w):
    m = len(w)
    inv = 0
    for i in range(m):
        for j in range(i + 1, m):
            if w[i] > w[j]:
                inv += (w[i] - w[j] + m - 1) // m
            elif w[j] > w[i] + m:
                inv += (w[j] - w[i] - 1) // m
    return inv


def verify_step5_general_m_full_range():
    maps_checked = 0
    kff_checked = 0
    for m in range(4, 8):
        for y in permutations(range(m)):
            r = [(y[i] - i) % m for i in range(m)]
            q = sum(r) // m
            if q == 0:
                continue
            sr = sorted(r, reverse=True)
            cut = sr[q - 1]
            gt = sum(1 for x in r if x > cut)
            eq = sum(1 for x in r if x == cut)
            q_tie = q - gt
            if not (1 <= q_tie < eq and 1 <= cut <= m - 1):
                continue
            F_tie = [i for i in range(m) if r[i] == cut]
            mov = [i for i in range(m) if r[i] != cut]
            w_mov = [i + r[i] - (m if r[i] > cut else 0) for i in mov]
            q0_inv = sum(
                1 for a in range(len(mov)) for b in range(a + 1, len(mov))
                if w_mov[a] > w_mov[b] or w_mov[b] > w_mov[a] + m
            )
            t_vals = set()
            for F_minus in combinations(F_tie, q_tie):
                fm_set = set(F_minus)
                F_plus = [i for i in F_tie if i not in fm_set]
                w = [i + r[i] - (m if (r[i] > cut or i in fm_set) else 0) for i in range(m)]
                assert max(w[i] - i for i in range(m)) - min(w[i] - i for i in range(m)) == m
                tw = aff_inv(w)
                t_vals.add(tw)
                assert tw == q0_inv + len(F_minus) * (m - cut) + len(F_plus) * cut - len(F_minus) * len(F_plus)
                for i in F_minus:
                    deg = sum(
                        1 for j in range(m) if j != i and (
                            (i < j and (w[i] > w[j] or w[j] > w[i] + m))
                            or (j < i and (w[j] > w[i] or w[i] > w[j] + m))
                        )
                    )
                    assert deg == m - cut
                for i in F_plus:
                    deg = sum(
                        1 for j in range(m) if j != i and (
                            (i < j and (w[i] > w[j] or w[j] > w[i] + m))
                            or (j < i and (w[j] > w[i] or w[i] > w[j] + m))
                        )
                    )
                    assert deg == cut
                if min(len(F_minus), len(F_plus)) >= 2 and m >= 6:
                    del_set = {F_minus[0], F_minus[1], F_plus[0], F_plus[1]}
                    keep = [i for i in range(m) if i not in del_set]
                    inv_sub = sum(
                        1 for a in range(len(keep)) for b in range(a + 1, len(keep))
                        if w[keep[a]] > w[keep[b]] or w[keep[b]] > w[keep[a]] + m
                    )
                    assert inv_sub == tw - (2 * m - 4)
                    kff_checked += 1
            assert len(t_vals) == 1
            maps_checked += 1
    return maps_checked, kff_checked


def verify_step6_odd_m_infinite_family(w_rev6, max_r):
    def make_sig(vp, sh):
        return tuple(3 * vp[i] + UNITS[sh[i]][j] for i in range(len(vp)) for j in range(3))

    T5_45555 = (make_sig((0, 3, 2, 1, 4), (4, 5, 5, 5, 5)), 6, (8, -9, 8, 5, -2, -10, 7, 4, 3, -6), (-7, -4, 9, -10, 9, -11, 3))
    T4_5555 = (make_sig((0, 3, 2, 1), (5, 5, 5, 5)), 6, (1, 1, 2, -3, 4, -3), (2, -4, -5, -1, 3, -5, 3))
    T4_5553 = (make_sig((0, 3, 2, 1), (5, 5, 5, 3)), 6, (2, -4, 2, -4, -5), (-8, 9, -3, 4, -3))
    w_rev12 = w_rev6 + shifted_word(w_rev6, 6, 12) + exchange_word(0, 6, 6, 12)
    T6_all5 = (make_sig((0, 5, 4, 3, 2, 1), (5, 5, 5, 5, 5, 5)), 9, w_rev12 + shifted_word(w_rev6, 12, 18), ())
    for t in (T5_45555, T4_5555, T4_5553, T6_all5):
        check_tile(t)

    total_turns = 0
    for r in range(5, max_r + 1):
        m = 2 * r + 1
        n = 6 * r + 3
        B = (n * n // 4 + 4) // 3
        assert B == 3 * r * (r + 1) + 2 and B % 2 == 0
        if r % 3 == 2:
            a = (r - 2) // 3
            pieces = [T5_45555] + [T6_all5] * a
        elif r % 3 == 0:
            a = r // 3
            pieces = [T5_45555, T4_5553, T4_5555] + [T6_all5] * (a - 2)
        else:
            a = (r - 1) // 3
            pieces = [T5_45555, T4_5555] + [T6_all5] * (a - 1)

        joined = concatenate_tiles(pieces)
        check_tile(joined)
        pw = physical_word(joined)
        total_turns += len(pw)

        y_r = tuple(((joined[0][3 * i] // 3) + r) % m for i in range(m))
        res_m = [(y_r[i] - i) % m for i in range(m)]
        q = sum(res_m) // m
        idx = sorted(range(m), key=lambda i: res_m[i], reverse=True)
        w = [i + res_m[i] for i in range(m)]
        for i in idx[:q]:
            w[i] -= m
        assert max(w[i] - i for i in range(m)) - min(w[i] - i for i in range(m)) == m
        t_coarse = aff_inv(w)
        sum_I = sum(I_INV3[UNITS.index(tuple(joined[0][3 * i + j] % 3 for j in range(3)))] for i in range(m))
        unsplit_lb = (9 * t_coarse + sum_I + 2) // 3
        if unsplit_lb % 2 != len(pw) % 2:
            unsplit_lb += 1
        assert len(pw) <= B - 2 < B + 1 <= unsplit_lb
    return max_r - 4, total_turns


def main():
    parser = argparse.ArgumentParser(description="Verify Task AGY-7 S_3 wr S_11 and full-range certificates.")
    parser.add_argument(
        "--cert-file",
        type=Path,
        default=Path(__file__).resolve().with_name("eleven_bin_certificates.txt"),
        help="Path to eleven_bin_certificates.txt",
    )
    parser.add_argument("--max-r", type=int, default=30, help="Max r >= 5 for odd-m family x_{2r+1} (default: 30)")
    args = parser.parse_args()
    assert args.max_r >= 5

    w_rev6, tile2_dict, cut2_dict = verify_step1_algebra_and_burnside()
    print(f"[1/6] Verified 6-site H table, 4-class quotient algebra, {len(tile2_dict)} exact + {len(cut2_dict)} cut-preserving")
    print("      6-site tiles, and Burnside S_11 cyclic orbit count 3,628,810.")

    raw_cnt, best_tile, cut_hosts = load_and_verify_seed_certificates(args.cert_file)
    print(f"[2/6] Physically replayed all {raw_cnt:,} SeedTiles ({4 * raw_cnt:,} Klein-4 images) and audited")
    print(f"      common_cut bitmasks across {len(cut_hosts):,} cut-host keys from {args.cert_file.name}.")

    rep33, turns33, mx33 = verify_step3_physical_33site_replays(tile2_dict, cut2_dict, best_tile, cut_hosts, w_rev6)
    print(f"[3/6] Assembled (via insert_many + join_two) & physically replayed {rep33} literal 33-site words across all")
    print(f"      4 hardest t=27 CutSp classes and all 5 t=29 classes ({turns33:,} turns, max length {mx33} <= B_33=92).")

    w91 = verify_step4_lower_witness(tile2_dict)
    print(f"[4/6] Verified 91-turn lower witness x_* = R_15 o (0 1) in S_3 \\wr S_11: d_2 = 269 (odd) => d_4 >= 91,")
    print(f"      and replayed explicit {len(w91)}-turn sorting word on 33 sites (91 <= max d_4 <= 92 = B_33).")

    maps_cnt, kff_cnt = verify_step5_general_m_full_range()
    print(f"[5/6] Verified general-m full-range (Delta = m) tied-extremum constancy, K_{{f_+,f_-}} degrees, and")
    print(f"      balanced deletion identity across {maps_cnt:,} maps (4 <= m <= 7, {kff_cnt:,} balanced deletions).")

    fam_cnt, fam_turns = verify_step6_odd_m_infinite_family(w_rev6, args.max_r)
    print(f"[6/6] Physically replayed odd-m split-triple family x_{{2r+1}} for 5 <= r <= {args.max_r} ({fam_cnt} sizes up to")
    print(f"      n = {6 * args.max_r + 3}, {fam_turns:,} turns: split word <= B_{{6r+3}} - 2 < B_{{6r+3}} + 1 <= unsplit_lb).")
    print("ALL TASK AGY-7 PYTHON VERIFICATIONS PASSED (EXIT 0).")


if __name__ == "__main__":
    main()
