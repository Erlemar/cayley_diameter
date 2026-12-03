#!/usr/bin/env python3
"""Standalone stdlib-only verifier for AGY-17:
Divisible-Gap Common-Diagonal Selection, All-Winding Affine Lower Bounds,
Parameterized Obstruction Families (B_q, H_q, P_1) with Explicit Remedies,
and General-Residue Local Offset & Guard-Site Accounting.

Run:
    python3 -B -W error new_diameter_results/verify_six_site_divisible_gap_selection.py
"""

from collections import deque
from itertools import combinations, permutations
import math
import random


# ---------------------------------------------------------------------------
# Basic Wrapped 4-Cycle, Affine Lift, and Cut-Rank Primitives
# ---------------------------------------------------------------------------

def b_cap(n):
    return (n * n + 4 + 11) // 12


def apply_turn(board, move):
    n = len(board)
    s = (abs(move) - 1) % n
    out = list(board)
    i0, i1, i2, i3 = s, (s + 1) % n, (s + 2) % n, (s + 3) % n
    if move > 0:
        out[i0], out[i1], out[i2], out[i3] = board[i1], board[i2], board[i3], board[i0]
    else:
        out[i0], out[i1], out[i2], out[i3] = board[i3], board[i0], board[i1], board[i2]
    return out


def apply_word(board, word):
    cur = list(board)
    for mv in word:
        cur = apply_turn(cur, mv)
    return cur


def invert_word(word):
    return [-mv for mv in reversed(word)]


def shift_word(word, shift, n):
    out = []
    for mv in word:
        st = ((abs(mv) - 1 + shift) % n) + 1
        out.append(st if mv > 0 else -st)
    return out


def adjacent_steps(move):
    i = abs(move) - 1
    return range(i, i + 3) if move > 0 else range(i + 2, i - 1, -1)


def edges_of_move(m, s_mod, mv):
    if mv > 0:
        return (s_mod % m, (s_mod + 1) % m, (s_mod + 2) % m)
    return ((s_mod + 2) % m, (s_mod + 1) % m, s_mod % m)


def minimum_lift(perm):
    n = len(perm)
    disp = [(perm[i] - i) % n for i in range(n)]
    k_low = sum(disp) // n
    for i in sorted(range(n), key=disp.__getitem__, reverse=True)[:k_low]:
        disp[i] -= n
    return [i + disp[i] for i in range(n)]


def outgoing_counts(lift):
    """Exact outgoing affine inversion count for each source wire 0..n-1."""
    n = len(lift)
    counts = []
    for i in range(n):
        wi = lift[i]
        cnt = 0
        for r in range(n):
            q0 = 1 if r <= i else 0
            first_val = lift[r] + q0 * n
            if first_val < wi:
                cnt += (wi - 1 - first_val) // n + 1
        counts.append(cnt)
    return counts


def perfect_finish(counts):
    """Reduced zero-triple sweep when all outgoing counts are divisible by 3 and 000 exists."""
    m = len(counts)
    code = list(counts)
    assert all(x % 3 == 0 for x in code)
    pkt = next(i for i in range(m) if code[i] == code[(i + 1) % m] == code[(i + 2) % m] == 0)
    word = []
    while any(code):
        i = (pkt - 1) % m
        if code[i]:
            word.append(i + 1)
            code[(i + 3) % m], code[i] = code[i] - 3, 0
        pkt = i
    return word


def step_code_linear(code, mv):
    out = list(code)
    for i in adjacent_steps(mv):
        a, b = out[i], out[i + 1]
        if a > b:
            out[i], out[i + 1] = b, a - 1
        else:
            out[i], out[i + 1] = b + 1, a
    return tuple(out)


def f_embed(m, cuts, i):
    c0, c1 = cuts
    return i + 3 * (1 + (i - c0) // m) + 3 * (1 + (i - c1) // m)


def chi_chamber(m, cuts, tie=0):
    d = cuts[0] - cuts[1]
    if d % m == 0:
        return math.floor((d + (-0.5 if tie == 0 else 0.5)) / m)
    return d // m


def packet_starts_2(m, cuts, tie=0):
    ch = chi_chamber(m, cuts, tie)
    return (cuts[0] + 3 + 3 * ch, cuts[1] - 3 * ch)


def comparison_network(m, word):
    """Manuscript (1058)-(1059) literal wire array A and Demazure comparator array H_W."""
    literal = list(range(m))
    network = list(range(m))
    for move in word:
        for edge in adjacent_steps(move):
            left, right = edge % m, (edge + 1) % m
            wrap = m if right == 0 else 0
            x, y = literal[left], literal[right] + wrap
            literal[left], literal[right] = y, x - wrap
            xh, yh = network[left], network[right] + wrap
            if xh < yh:
                network[left], network[right] = yh, xh - wrap
    return literal, network


def packet_cost(arr, a, e):
    """Manuscript (1058): C(a, e) = a - e + 2 * R_arr(a, e)."""
    m = len(arr)
    rank = sum(max(0, (e - 1 - i) // m - (a - 1 - src) // m) for i, src in enumerate(arr))
    return a - e + 2 * rank


def rank_left(arr, a, e):
    """Exact R_arr(a, e) = #{j < e : arr(j) >= a}."""
    m = len(arr)
    return sum(max(0, (e - 1 - i) // m - (a - 1 - src) // m) for i, src in enumerate(arr))


def rank_right(arr, a, e):
    """Exact R*_arr(a, e) = #{j >= e : arr(j) < a}."""
    m = len(arr)
    return sum(max(0, (a - 1 - src) // m - (e - 1 - i) // m) for i, src in enumerate(arr))


def invert_periodic_lift(u):
    """Given balanced bijection u on Z/mZ, return u^{-1} on [0..m-1]."""
    m = len(u)
    inv = [None] * m
    for x in range(m):
        q, r = divmod(u[x], m)
        inv[r] = x - q * m
    return inv


# ---------------------------------------------------------------------------
# Two-Packet Physical Compiler & Folded Transport ((1060), (1065))
# ---------------------------------------------------------------------------

def single_packet_dp(m, word, a, e):
    span = abs(e - a) + 4 * len(word) + m + 8
    lo = min(a, e) - span
    hi = max(a, e) + span
    inf = 10**9
    T = len(word)
    dp = [{a: 0}]
    parent = []
    for t in range(T):
        mv = word[t]
        s = abs(mv) - 1
        eps = 1 if mv > 0 else -1
        cur = dp[-1]
        nxt = {}
        par = {}
        for c, cost in cur.items():
            if c < lo or c > hi:
                continue
            j = (c - s) % m
            if j == 0 or j >= 4:
                branches = ((c, 0),)
            elif eps == 1:
                branches = ((c - 1, 1), (c + (4 - j), 4 - j))
            else:
                branches = ((c + 1, 1), (c - j, j))
            for nc, add in branches:
                nv = cost + add
                if nv < nxt.get(nc, inf):
                    nxt[nc] = nv
                    par[nc] = c
        dp.append(nxt)
        parent.append(par)
    best_end = min(dp[T], key=lambda c: dp[T][c] + abs(e - c))
    total = dp[T][best_end] + abs(e - best_end)
    path = [0] * (T + 1)
    path[T] = best_end
    for t in range(T - 1, -1, -1):
        path[t] = parent[t][path[t + 1]]
    return total, path


def compile_pass_or_free_step(m, before_cuts, before_tie, after_cuts, after_tie, child_move=0):
    n = m + 6
    w = [None] * n
    lengths = [0] * n
    old_src = [f_embed(m, before_cuts, i) for i in range(m)]
    old_dst = [f_embed(m, after_cuts, i) for i in range(m)]
    p_src = packet_starts_2(m, before_cuts, before_tie)
    p_dst = packet_starts_2(m, after_cuts, after_tie)

    def assign(src, dst, width):
        lengths[dst % n] = width
        for j in range(width):
            w[(src + j) % n] = dst + j - ((src + j) // n) * n

    s = abs(child_move) - 1
    for i in range(m):
        target = i
        k = (i - s) % m
        if child_move and k < 4:
            if child_move > 0:
                target += 3 if k == 0 else -1
            else:
                target += -3 if k == 3 else 1
        assign(old_src[i], old_dst[target % m] + (target // m) * n, 1)

    for src, dst in zip(p_src, p_dst):
        assign(src, dst, 3)

    assert sum(w) == n * (n - 1) // 2
    res = []

    def rotate_aff(arr, mv):
        idx = abs(mv) - 1
        blk = [arr[(idx + j) % n] + ((idx + j) // n) * n for j in range(4)]
        out = blk[1:] + blk[:1] if mv > 0 else blk[-1:] + blk[:-1]
        for j, val in enumerate(out):
            arr[(idx + j) % n] = val - ((idx + j) // n) * n

    def emit(at, sgn):
        mv = sgn * (at % n + 1)
        rotate_aff(w, mv)
        res.append(mv)

    if child_move:
        span = f_embed(m, before_cuts, s + 3) - f_embed(m, before_cuts, s)
        assert span % 3 == 0
        for off in range(0, span, 3):
            if child_move > 0:
                emit(f_embed(m, before_cuts, s) + off, 1)
            else:
                emit(f_embed(m, before_cuts, s + 3) - 3 - off, -1)

    while True:
        for i, a in enumerate(w):
            left = lengths[a % n]
            if not left:
                continue
            j = i + left
            b = w[j % n] + (j // n) * n
            if a < b:
                continue
            right = lengths[b % n]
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
            assert w == list(range(n))
            return res


def compile_two_phase_step(m, b_cuts, b_tie, a_cuts, a_tie, child_move):
    if child_move == 0:
        return compile_pass_or_free_step(m, b_cuts, b_tie, a_cuts, a_tie, 0)
    s = abs(child_move) - 1
    mid_cuts = list(b_cuts)
    for r in range(2):
        j = (b_cuts[r] - s) % m
        if j in (1, 2, 3):
            if child_move > 0 and a_cuts[r] == b_cuts[r] + (4 - j):
                mid_cuts[r] = a_cuts[r]
            elif child_move < 0 and a_cuts[r] == b_cuts[r] - j:
                mid_cuts[r] = a_cuts[r]
    mid_cuts = tuple(mid_cuts)
    if (mid_cuts[0] - mid_cuts[1]) % m != 0:
        mid_tie = 0
    elif mid_cuts == a_cuts:
        mid_tie = a_tie
    elif mid_cuts == b_cuts:
        mid_tie = b_tie
    else:
        ch_b = chi_chamber(m, b_cuts, b_tie)
        ch_a = chi_chamber(m, a_cuts, a_tie)
        mid_tie = 0
        for cand in (0, 1):
            ch_m = chi_chamber(m, mid_cuts, cand)
            if min(ch_b, ch_a) <= ch_m <= max(ch_b, ch_a):
                mid_tie = cand
                break
    w1 = [] if (mid_cuts == b_cuts and mid_tie == b_tie) else compile_pass_or_free_step(
        m, b_cuts, b_tie, mid_cuts, mid_tie, 0)
    w2 = compile_pass_or_free_step(m, mid_cuts, mid_tie, a_cuts, a_tie, child_move)
    return w1 + w2


def folded_transport(m, child, start, start_tie, end, end_tie):
    solutions = [single_packet_dp(m, child, a, e) for a, e in zip(start, end)]
    paths = [path for _, path in solutions]
    strip = chi_chamber(m, start, start_tie)
    last_strip = chi_chamber(m, end, end_tie)
    initial_strip = strip
    direction = 1 if last_strip > strip else -1
    original = start
    physical = []

    def fold(cuts):
        x, y = cuts
        residue = (x - y - strip * m) % (2 * m)
        diff = strip * m + min(residue, 2 * m - residue)
        pair = ((x + y + diff) // 2, (x + y - diff) // 2)
        tie = int(diff % m == 0 and diff // m == strip)
        return pair, tie

    def enter_next_strip():
        nonlocal strip
        if strip == last_strip:
            return
        wall = m * (strip + 1 if direction > 0 else strip)
        if original[0] - original[1] == wall:
            pair, before = fold(original)
            strip += direction
            physical.extend(compile_two_phase_step(m, pair, before, pair, 1 - before, 0))

    def emit(next_cuts, move):
        nonlocal original
        old, old_tie = fold(original)
        new, new_tie = fold(next_cuts)
        physical.extend(compile_two_phase_step(m, old, old_tie, new, new_tie, move))
        original = next_cuts
        enter_next_strip()

    def free_to(cuts):
        for r in range(2):
            while original[r] != cuts[r]:
                nxt = list(original)
                nxt[r] += 1 if cuts[r] > nxt[r] else -1
                emit(tuple(nxt), 0)

    enter_next_strip()
    for t, move in enumerate(child):
        after = tuple(path[t + 1] for path in paths)
        mid = list(original)
        for r, c in enumerate(original):
            j = (c - abs(move) + 1) % m
            if 0 < j < 4:
                exit_cut = c + 4 - j if move > 0 else c - j
                if after[r] == exit_cut:
                    mid[r] = exit_cut
        free_to(mid)
        emit(after, move)
    free_to(end)
    assert strip == last_strip and fold(original)[0] == end
    assert len(physical) == len(child) + sum(cost for cost, _ in solutions) + 3 * abs(strip - initial_strip)
    return physical


def monotone_middle(m, child, start, end, exchange):
    _, h_net = comparison_network(m, child)
    assert end[0] <= start <= end[1] and end[1] - end[0] == m
    assert packet_cost(h_net, start, end[0]) == start - end[0]
    assert packet_cost(h_net, start, end[1]) == end[1] - start
    cuts = (start, start)
    middle = []
    for move in child:
        s0 = abs(move) - 1
        left, right = cuts
        jl = (left - s0) % m
        if 0 < jl < 4:
            left -= 1 if move > 0 else jl
        jr = (right - s0) % m
        if 0 < jr < 4:
            right += 4 - jr if move > 0 else 1
        new = (left, right)
        assert end[0] <= new[0] <= cuts[0] <= start <= cuts[1] <= new[1] <= end[1]
        middle.extend(compile_two_phase_step(m, cuts, int(cuts == end), new, int(new == end), move))
        cuts = new
    middle.extend(compile_two_phase_step(m, cuts, int(cuts == end), end, 1, 0))
    if exchange:
        middle.extend(compile_two_phase_step(m, end, 1, end, 0, 0))
    assert len(middle) == len(child) + m + 3 * int(exchange)
    return middle


def project_live_trace(n, marks_init, z0_init, phys_word):
    marks_l = list(marks_init)
    cur_z = z0_init
    out_trace = []
    for move in phys_word:
        mark_at = {s: i for i, s in enumerate(marks_l)}
        marked_set = set(marks_l)
        live = [(cur_z + i) % n for i in range(n) if (cur_z + i) % n not in marked_set]
        live_at = {s: i for i, s in enumerate(live)}
        for left in edges_of_move(n, abs(move) - 1, move):
            right = (left + 1) % n
            a = mark_at.get(left)
            b = mark_at.get(right)
            if a is None and b is None:
                out_trace.append(live_at[left])
            elif a is not None and b is not None:
                marks_l[a], marks_l[b] = right, left
                mark_at[left], mark_at[right] = b, a
            else:
                src, dst = (left, right) if a is not None else (right, left)
                lbl = mark_at.pop(src)
                j = live_at.pop(dst)
                marks_l[lbl], mark_at[dst] = dst, lbl
                live[j], live_at[src] = src, j
        cur_z = live[0]
    return tuple(out_trace)


# ---------------------------------------------------------------------------
# Scattered Two-Triple Gather Helper (for All-20-Splits Verification)
# ---------------------------------------------------------------------------

def build_residue_gather_table():
    width = 11
    moves = [s for i in range(1, width - 2) for s in (i, -i)]
    table = {}
    for r1 in range(3):
        for r2 in range(3):
            init = ['L'] * width
            init[2], init[3 + r1], init[4 + r1 + r2] = 0, 1, 2
            target_mid = 3 + r1
            root = tuple(range(width))
            dist = {root: ()}
            q = deque([root])
            found = {}
            while q and len(found) < 6:
                u = q.popleft()
                w = dist[u]
                st = [init[k] for k in u]
                mp = [i for i, x in enumerate(st) if x != 'L']
                if mp[2] - mp[0] == 2:
                    pi = (st[mp[0]], st[mp[1]], st[mp[2]])
                    if pi not in found:
                        found[pi] = (len(w), w, mp[0] - target_mid)
                if len(w) >= 4:
                    continue
                for mv in moves:
                    s0 = abs(mv) - 1
                    lst = list(u)
                    lst[s0:s0 + 4] = [lst[s0 + 1], lst[s0 + 2], lst[s0 + 3], lst[s0]] if mv > 0 else \
                                     [lst[s0 + 3], lst[s0], lst[s0 + 1], lst[s0 + 2]]
                    vt = tuple(lst)
                    if vt not in dist:
                        dist[vt] = w + (mv,)
                        q.append(vt)
            for pi, val in found.items():
                table[(r1, r2, pi)] = val
    return table


def gather_scattered_pair(n, board, t0_labels, t1_labels, res_table):
    cur = list(board)
    word = []

    def gather_one(labels, avoid_set, pi_order):
        pos_map = {cur[i]: i for i in range(n)}
        pts = [pos_map[x] for x in labels]
        cyc = sorted((p, idx) for idx, p in enumerate(pts))
        chosen = None
        for start in range(3):
            a_p, a_i = cyc[start]
            b_p, b_i = cyc[(start + 1) % 3]
            c_p, c_i = cyc[(start + 2) % 3]
            b_u = b_p if b_p > a_p else b_p + n
            c_u = c_p if c_p > b_u else (c_p + n if c_p + n > b_u else c_p + 2 * n)
            if not any((z % n) in avoid_set for z in range(a_p, c_u + 1)):
                chosen = ((a_p, b_u, c_u), (a_i, b_i, c_i))
                break
        assert chosen is not None
        (x0, x1, x2), init_ord = chosen
        g1, g2 = x1 - x0 - 1, x2 - x1 - 1
        r1, r2 = g1 % 3, g2 % 3
        while x1 - x0 - 1 >= 3:
            word.append((x0 % n) + 1)
            x0 += 3
        while x2 - x1 - 1 >= 3:
            word.append(-((x2 - 3) % n + 1))
            x2 -= 3
        inv_init = [0, 0, 0]
        for slot, orig in enumerate(init_ord):
            inv_init[orig] = slot
        rel_pi = tuple(inv_init[p] for p in pi_order)
        _, loc_w, shift_mid = res_table[(r1, r2, rel_pi)]
        win_start = x0 - 2
        for mv in loc_w:
            st = ((win_start + abs(mv) - 1) % n) + 1
            word.append(st if mv > 0 else -st)
        return (x1 + shift_mid) % n

    p0 = gather_one(t0_labels, set(), (0, 1, 2))
    cur = apply_word(board, word)
    occ0 = {(p0 + j) % n for j in range(3)}
    w_len_before = len(word)
    p1 = gather_one(t1_labels, occ0, (0, 1, 2))
    cur = apply_word(cur, word[w_len_before:])
    return word, cur, p0, p1


# ---------------------------------------------------------------------------
# Divisible-Gap Leading/Trailing Gather & Inherited Contraction
# ---------------------------------------------------------------------------

def divisible_gap_gathers(n, a, b, zk):
    """Build leading-edge source gather U and trailing-edge target gather V on Z/nZ (with zk[0] == 0)."""
    assert zk[0] == 0
    gaps = [(zk[(j + 1) % 6] - zk[j] - 1) % n for j in range(6)]
    assert all(g % 3 == 0 for g in gaps)
    u_word = []
    for idx in (1, 2):
        pos = zk[idx]
        while pos > idx:
            u_word.append(-((pos - 3) % n + 1))
            pos -= 3
    for idx in (4, 3):
        pos = zk[idx]
        while pos < zk[5] - (5 - idx):
            u_word.append(pos % n + 1)
            pos += 3

    l_dst = tuple((zk[j] - a) % n for j in range(3))
    r_dst = tuple((zk[j] + b) % n for j in range(3, 6))
    v_word = []
    for idx in (1, 0):
        pos = l_dst[idx]
        rem = (l_dst[2] - pos - (2 - idx)) % n
        while rem > 0:
            v_word.append(pos % n + 1)
            pos = (pos + 3) % n
            rem -= 3
    for idx in (1, 2):
        pos = r_dst[idx]
        rem = (pos - r_dst[0] - idx) % n
        while rem > 0:
            v_word.append(-((pos - 3) % n + 1))
            pos = (pos - 3) % n
            rem -= 3
    return u_word, v_word, gaps


# ---------------------------------------------------------------------------
# Verification Suites 1 - 6
# ---------------------------------------------------------------------------

def verify_suite_1_parent_wire_ranks():
    """Suite 1: Exact parent-wire formulas for (1059)/(1066) cut ranks & cyclic sum <= 2m."""
    rng = random.Random(2026112901)
    splits_checked = 0
    word_checks = 0
    for _ in range(120):
        k_blocks = rng.randint(3, 8)
        m = 3 * k_blocks
        n = m + 6
        a = rng.randint(3, n - 3)
        b = n - a
        cuts = sorted(rng.randint(0, k_blocks) for _ in range(5))
        bounds = [0] + cuts + [k_blocks]
        gaps = [3 * (bounds[i + 1] - bounds[i]) for i in range(6)]
        z6 = [0]
        for g in gaps[:-1]:
            z6.append(z6[-1] + 1 + g)
        rem_sites = [i for i in range(n) if i not in z6]
        low_all = set(z6[:3]) | set(rng.sample(rem_sites, b - 3))
        w = [i - a if i in low_all else i + b for i in range(n)]
        for _ in range(n * 3):
            u, v = rng.sample(rem_sites, 2)
            if -a <= w[v] - u <= b and -a <= w[u] - v <= b:
                w[u], w[v] = w[v], w[u]
        p_board = [x % n for x in w]
        ell_w = sum(outgoing_counts(w))
        assert ell_w == sum(outgoing_counts(minimum_lift(p_board)))

        def w_ext(u):
            qd, rm = divmod(u, n)
            return w[rm] + qd * n

        cyc_sum = 0
        for k_or in range(6):
            rot = z6[k_or]
            zk_unw = [rot + ((z6[(k_or + j) % 6] - rot) % n) for j in range(6)]
            rho_L = sum(1 for u in range(zk_unw[0] + 1, zk_unw[2]) if u != zk_unw[1] and w_ext(u) < zk_unw[2] - a)
            rho_R = sum(1 for u in range(zk_unw[3] + 1, zk_unw[5]) if u != zk_unw[4] and w_ext(u) > zk_unw[3] + b)
            cyc_sum += rho_L + rho_R

            pc = [(p_board[(i + rot) % n] - rot) % n for i in range(n)]
            zk = [x - rot for x in zk_unw]
            u_word, v_word, gk = divisible_gap_gathers(n, a, b, zk)
            gL, gR = gk[0] + gk[1], gk[3] + gk[4]
            dL, dR = a - gL, b - gR
            c0, c1 = 0, m - gk[5]
            e0, e1 = 3 - dL, c1 + (dR - 3)

            # Construct exact inherited balanced child lift v_inh:
            live_u = [u for u in range(rot + 1, rot + n) if (u % n) not in set(z6)]
            base_y = zk_unw[2] - a
            unmarked_y = [y for y in range(base_y + 1, base_y + n) if ((y - b) % n) not in set(z6)]
            y_mod = {yv % n: (e0 + j, yv) for j, yv in enumerate(unmarked_y)}
            v_inh = []
            for u_site in live_u:
                wy = w_ext(u_site)
                jb, yref = y_mod[wy % n]
                v_inh.append(jb + ((wy - yref) // n) * m)

            assert sum(v_inh[x] - x for x in range(m)) == 0
            assert sum(outgoing_counts(v_inh)) == ell_w - 3 * (n - 3)
            inv_inh = invert_periodic_lift(v_inh)
            assert rank_left(inv_inh, c0, e0) == rho_L
            assert rank_right(inv_inh, c1, e1) == rho_R

            # Verify unconditional (1066) identity: (3-dL)_+ + r0(W) == R_{H_W}(c0, e0):
            if splits_checked < 40:
                rand_w = [rng.choice((-1, 1)) * rng.randint(1, m) for _ in range(6)]
                _, h_net = comparison_network(m, rand_w)
                c0_w = packet_cost(h_net, c0, e0)
                c1_w = packet_cost(h_net, c1, e1)
                r0_w = (c0_w - abs(e0 - c0)) // 2
                r1_w = (c1_w - abs(e1 - c1)) // 2
                assert max(0, 3 - dL) + r0_w == rank_left(h_net, c0, e0)
                assert max(0, 3 - dR) + r1_w == rank_right(h_net, c1, e1)
                word_checks += 1
            splits_checked += 1

        assert cyc_sum <= 2 * m
    print(f"[PASS] Suite 1 (Parent-Wire Cut-Rank Formulas & Cyclic Sum <= 2m): {splits_checked} splits, {word_checks} H_W checks")


def verify_suite_2_grand_affine_identity():
    """Suite 2: All-winding affine identity ell(u) + 3*C_{u^-1}(c0,e0) + 3*C_{u^-1}(c1,e1) + 9*|chi_e-chi_c| == ell(w_tilde)."""
    rng = random.Random(2026112902)
    checked = 0
    for _ in range(600):
        m = rng.randint(4, 15)
        n = m + 6
        c0, c1 = rng.randint(-m, m), rng.randint(-m, m)
        ts = rng.randint(0, 1) if (c0 - c1) % m == 0 else 0
        e0, e1 = rng.randint(-2 * m, 2 * m), rng.randint(-2 * m, 2 * m)
        te = rng.randint(0, 1) if (e0 - e1) % m == 0 else 0

        perm = list(range(m))
        rng.shuffle(perm)
        u = list(minimum_lift(perm))
        for _ in range(rng.randint(0, 5)):
            x, y = rng.sample(range(m), 2)
            u[x] += m
            u[y] -= m
        assert sum(u[x] - x for x in range(m)) == 0

        inv_u = invert_periodic_lift(u)
        ell_u = sum(outgoing_counts(u))
        c0_cost = packet_cost(inv_u, c0, e0)
        c1_cost = packet_cost(inv_u, c1, e1)
        ch_c = chi_chamber(m, (c0, c1), ts)
        ch_e = chi_chamber(m, (e0, e1), te)
        lhs = ell_u + 3 * c0_cost + 3 * c1_cost + 9 * abs(ch_e - ch_c)

        ps_c = packet_starts_2(m, (c0, c1), ts)
        ps_e = packet_starts_2(m, (e0, e1), te)
        w_tilde = [None] * n
        for r in range(2):
            for j in range(3):
                src_z, dst_z = ps_c[r] + j, ps_e[r] + j
                qd, rm = divmod(src_z, n)
                w_tilde[rm] = dst_z - qd * n
        for x in range(m):
            src_z = f_embed(m, (c0, c1), x)
            dst_z = f_embed(m, (e0, e1), u[x])
            qd, rm = divmod(src_z, n)
            w_tilde[rm] = dst_z - qd * n
        assert sum(w_tilde[z] - z for z in range(n)) == 0
        ell_w_tilde = sum(outgoing_counts(w_tilde))
        assert lhs == ell_w_tilde
        w_rel_min = minimum_lift([x % n for x in w_tilde])
        assert ell_w_tilde >= sum(outgoing_counts(w_rel_min))
        checked += 1
    print(f"[PASS] Suite 2 (Grand All-Winding Affine Identity): {checked} random (including non-minimum) lifts")


def verify_suite_3_positive_scattered_theorem():
    """Suite 3: Positive scattered divisible-gap theorem (exact |W| + N - 3 when d_L,d_R>=3 and rho_L=rho_R=0)."""
    rng = random.Random(2026112903)
    replayed = 0
    total_turns = 0
    for k_blocks in (4, 6, 8, 10):
        m = 3 * k_blocks
        n = m + 6
        for _ in range(8):
            # Build a scattered divisible-gap arrangement with min(a, b) >= m//3 + 3:
            cuts = sorted(rng.randint(0, k_blocks) for _ in range(5))
            bounds = [0] + cuts + [k_blocks]
            gaps = [3 * (bounds[i + 1] - bounds[i]) for i in range(6)]
            a = m // 2 + 3
            b = n - a
            # Find orientation k_or guaranteed by (1062) with G_L <= a - 3 and G_R <= b - 3:
            k_or = next(
                i for i in range(6)
                if gaps[i] + gaps[(i + 1) % 6] <= a - 3 and gaps[(i + 3) % 6] + gaps[(i + 4) % 6] <= b - 3
            )
            gk = [gaps[(k_or + j) % 6] for j in range(6)]
            zk = [0]
            for g in gk[:-1]:
                zk.append(zk[-1] + 1 + g)
            gL, gR = gk[0] + gk[1], gk[3] + gk[4]
            dL, dR = a - gL, b - gR
            assert dL >= 3 and dR >= 3

            # Construct non-trivial balanced child v on m sites by shuffling 3-blocks within displacement
            # strip [-(dL - 3), +(dR - 3)] (generalizing -A <= v(i) - i <= B of (1064) to scattered marks!),
            # keeping one stationary 3-block so 000 exists and all outgoing counts are divisible by 3:
            c0, c1 = 0, m - gk[5]
            e0, e1 = 3 - dL, c1 + (dR - 3)
            max_blk_disp = min(dL - 3, dR - 3) // 3
            v = list(range(m))
            if max_blk_disp >= 1 and k_blocks >= 3:
                # Disjoint adjacent 3-block swaps (each block moves by +-3 <= 3 * max_blk_disp, leaving block 0 fixed!):
                idx_b = 1
                while idx_b + 1 < k_blocks:
                    if rng.random() < 0.7:
                        for d in range(3):
                            v[3 * idx_b + d] = 3 * (idx_b + 1) + d
                            v[3 * (idx_b + 1) + d] = 3 * idx_b + d
                        idx_b += 2
                    else:
                        idx_b += 1
            assert sum(v[x] - x for x in range(m)) == 0
            oc_v = outgoing_counts(v)
            assert all(x % 3 == 0 for x in oc_v)

            # Reconstruct exact full-width parent lift w_parent in [-a, b] from (zk, a, b, v):
            # Inverse of Suite 1's contraction:
            #   w_parent(zk[0..2]) = zk[0..2] - a, w_parent(zk[3..5]) = zk[3..5] + b,
            #   and live_u[x] (x=0..m-1) maps to unmarked_y(v[x])!
            u_word, v_word, _ = divisible_gap_gathers(n, a, b, zk)
            ts = 1 if c1 == m else 0
            te = 1 if (e0 - e1) == -2 * m else 0
            ps_c = packet_starts_2(m, (c0, c1), ts)
            live_u = [u for u in range(1, n) if u not in set(zk)]
            base_y = zk[2] - a
            unmarked_y = [y for y in range(base_y + 1, base_y + n) if ((y - b) % n) not in set(zk)]

            def unmarked_at(j_idx):
                qp, rm = divmod(j_idx - e0, m)
                return unmarked_y[rm] + qp * n

            w_parent = [None] * n
            for j in range(3):
                w_parent[zk[j]] = zk[j] - a
            for j in range(3, 6):
                w_parent[zk[j]] = zk[j] + b
            for x, u_site in enumerate(live_u):
                w_parent[u_site] = unmarked_at(v[x])

            assert sum(w_parent[i] - i for i in range(n)) == 0
            assert all(-a <= w_parent[i] - i <= b for i in range(n))
            p_board = [x % n for x in w_parent]
            assert sum(outgoing_counts(w_parent)) == sum(outgoing_counts(minimum_lift(p_board))) == sum(oc_v) + 3 * (n - 3)

            # Verify parent-wire ranks vanish and lifted reduced word has exact length |W| + N - 3:
            def w_ext(u_idx):
                qd, rm = divmod(u_idx, n)
                return w_parent[rm] + qd * n
            assert sum(1 for u in range(zk[0] + 1, zk[2]) if u != zk[1] and w_ext(u) < zk[2] - a) == 0
            assert sum(1 for u in range(zk[3] + 1, zk[5]) if u != zk[4] and w_ext(u) > zk[3] + b) == 0

            ch_word = perfect_finish(oc_v)
            mid_word = folded_transport(m, ch_word, (c0, c1), ts, (e0, e1), te)
            assert len(mid_word) == len(ch_word) + dL + dR - 3
            parent_word = u_word + mid_word + invert_word(v_word)
            assert len(parent_word) == len(ch_word) + n - 3
            assert apply_word(p_board, parent_word) == list(range(n))
            marks_src = tuple((ps_c[r] + j) % n for r in range(2) for j in range(3))
            exp_trace = tuple(j for mv in ch_word for j in edges_of_move(m, abs(mv) - 1, mv))
            assert project_live_trace(n, set(marks_src), f_embed(m, (c0, c1), 0) % n, mid_word) == exp_trace
            replayed += 1
            total_turns += len(parent_word)
    print(f"[PASS] Suite 3 (Positive Scattered Divisible-Gap Theorem): {replayed} scattered parents sorted at exact |W|+N-3 ({total_turns} turns)")


def build_Bq(q):
    gap = 6 * q
    s = gap + 1
    n = 6 * s
    t = 3 * s
    m = 6 * gap
    z6 = [r * s for r in range(6)]
    w = [None] * n
    for r in range(3):
        w[z6[r]] = z6[r] - t
    for r in range(3, 6):
        w[z6[r]] = z6[r] + t
    for r in range(6):
        base = r * s + 1
        for j in range(0, gap, 6):
            for d in range(3):
                w[base + j + d] = (base + j + 3 + d) - t
                w[base + j + 3 + d] = (base + j + d) + t
    return n, m, t, s, z6, w, [x % n for x in w]


def verify_suite_4_Bq_and_dual_remedies():
    """Suite 4: Obstruction family B_q (N=36q+6) failing (1066) across all windings + Remedy A & Remedy B."""
    for q in (1, 2, 3, 4):
        n, m, t, s, z6, w, p_board = build_Bq(q)
        bn, bm = b_cap(n), b_cap(m)
        assert t >= m // 3 + 3
        assert list(minimum_lift(p_board)) == w
        # Unique 6 common-diagonal marks on D_t:
        assert [i for i in range(n) if (p_board[i] - i) % n == t] == z6
        d2_p = sum(outgoing_counts(w))
        assert d2_p == 324 * q * q + 54 * q + 9

        # 1. Verify (1066) failure across all 6 cyclic splits & ALL windings (via d_2(B_src, B_dst) == d_2(B_q)):
        for k_or in range(6):
            rot = z6[k_or]
            pc = [(p_board[(i + rot) % n] - rot) % n for i in range(n)]
            zk = [(z6[(k_or + j) % 6] - rot) % n for j in range(6)]
            u_word, v_word, _ = divisible_gap_gathers(n, t, t, zk)
            assert len(u_word) + len(v_word) == 24 * q
            b_src = apply_word(pc, u_word)
            b_dst = apply_word(list(range(n)), v_word)
            pos_d = {lab: i for i, lab in enumerate(b_dst)}
            d2_mid = sum(outgoing_counts(minimum_lift([pos_d[lab] for lab in b_src])))
            assert d2_mid == d2_p
            lb_all_windings = 24 * q + d2_mid // 3
            assert lb_all_windings == 108 * q * q + 42 * q + 3 == bn + (6 * q - 1) > bn

        # 2. Remedy A: Same common-diagonal marks Z_6, middle-mark gather onto z_1, z_4 + clean non-inherited child winding:
        u_mid = []
        for start_p, lim_p in ((0, s - 1), (3 * s, 4 * s - 1)):
            pos = start_p
            while pos < lim_p:
                u_mid.append(pos + 1)
                pos += 3
        for start_p, lim_p in ((2 * s, s + 1), (5 * s, 4 * s + 1)):
            pos = start_p
            while pos > lim_p:
                u_mid.append(-(pos - 2))
                pos -= 3
        assert len(u_mid) == 8 * q
        v_mid = list(u_mid)
        b_src_m = apply_word(p_board, u_mid)
        b_dst_m = apply_word(list(range(n)), v_mid)
        c0_m, c1_m = 6 * q, 24 * q
        e0_m, e1_m = -12 * q, 42 * q
        src_l = [b_src_m[f_embed(m, (c0_m, c1_m), i) % n] for i in range(m)]
        dst_l = [b_dst_m[f_embed(m, (e0_m, e1_m), i) % n] for i in range(m)]
        pos_dm = {lab: i for i, lab in enumerate(dst_l)}
        qp_m = [pos_dm[lab] for lab in src_l]
        u_clean = list(minimum_lift(qp_m))
        for x in range(m):
            while (e0_m - 1 - u_clean[x]) // m > (c0_m - 1 - x) // m:
                u_clean[x] += m
            while (c1_m - 1 - x) // m > (e1_m - 1 - u_clean[x]) // m:
                u_clean[x] -= m
        assert sum(u_clean[x] - x for x in range(m)) == 0
        oc_clean = outgoing_counts(u_clean)
        assert all(x % 3 == 0 for x in oc_clean)
        ch_w_a = perfect_finish(oc_clean)
        mid_a = folded_transport(m, ch_w_a, (c0_m, c1_m), 0, (e0_m, e1_m), 0)
        word_a = u_mid + mid_a + invert_word(v_mid)
        assert len(word_a) == 108 * q * q + 34 * q + 3 == bn - (2 * q + 1) <= bn
        assert apply_word(p_board, word_a) == list(range(n))

        # 3. Remedy B: Alternate contiguous off-diagonal 6-block {1..6} subseteq I_0 (exact geodesic d_2/3!):
        rot_b = 1
        pc_b = [(p_board[(i + rot_b) % n] - rot_b) % n for i in range(n)]
        p_half = m // 2
        src_lb = [pc_b[f_embed(m, (0, 0), i) % n] for i in range(m)]
        dst_lb = [f_embed(m, (-p_half, p_half), i) % n for i in range(m)]
        pos_db = {lab: i for i, lab in enumerate(dst_lb)}
        oc_b = outgoing_counts(minimum_lift([pos_db[lab] for lab in src_lb]))
        assert all(x % 3 == 0 for x in oc_b)
        ch_w_b = perfect_finish(oc_b)
        assert len(ch_w_b) <= bm
        mid_b = monotone_middle(m, ch_w_b, 0, (-p_half, p_half), exchange=False)
        word_b = shift_word(mid_b, rot_b, n)
        assert len(word_b) == d2_p // 3 == 108 * q * q + 18 * q + 3 == bn - (18 * q + 1) <= bn
        assert apply_word(p_board, word_b) == list(range(n))

    print("[PASS] Suite 4 (B_q Obstruction q=1..4 & Dual Remedies A/B): (1066) >= B_N+6q-1, mid-gather = B_N-(2q+1), geodesic = B_N-(18q+1)")


def verify_suite_5_Hq_and_P1():
    """Suite 5: Smallest witness P_1 (N=24) & Hybrid family H_q (N=72q+6) defeating ALL 20 splits of Z_6."""
    res_table = build_residue_gather_table()

    # 5A. Smallest equidistant divisible-gap witness P_1 (N = 24, m = 18, gaps = (3,3,3,3,3,3), a = b = 12 >= 9):
    n1, m1, t1, s1 = 24, 18, 12, 4
    z6_1 = [0, 4, 8, 12, 16, 20]
    w1 = [None] * n1
    for r in range(3):
        w1[z6_1[r]] = z6_1[r] - t1
    for r in range(3, 6):
        w1[z6_1[r]] = z6_1[r] + t1
    for r in range(6):
        b3 = r * s1 + 1
        if r % 2 == 0:
            w1[b3], w1[b3 + 1], w1[b3 + 2] = b3 - 11, (b3 + 1) - 11, (b3 + 2) + 10
        else:
            w1[b3], w1[b3 + 1], w1[b3 + 2] = b3 - 10, (b3 + 1) + 11, (b3 + 2) + 11
    p1 = [x % n1 for x in w1]
    assert list(minimum_lift(p1)) == w1
    assert [i for i in range(n1) if (p1[i] - i) % n1 == t1] == z6_1
    for k_or in range(6):
        rot = z6_1[k_or]
        pc = [(p1[(i + rot) % n1] - rot) % n1 for i in range(n1)]
        zk = [(z6_1[(k_or + j) % 6] - rot) % n1 for j in range(6)]
        u_w, v_w, _ = divisible_gap_gathers(n1, t1, t1, zk)
        b_s, b_d = apply_word(pc, u_w), apply_word(list(range(n1)), v_w)
        pos_d = {lab: i for i, lab in enumerate(b_d)}
        d2_m = sum(outgoing_counts(minimum_lift([pos_d[x] for x in b_s])))
        assert len(u_w) + len(v_w) + (d2_m + 2) // 3 == 50 > b_cap(24) == 49
        # And in (1066): rho_L = rho_R = 3, ell(v) = 69 => 21 + 23 + 12 = 56 > 49!
    p1_sort_word = [
        4, 7, -13, -12, -19, 17, -14, -16, -22, -23, 2, 1, 24, 21, 20, 18,
        17, 15, 13, 10, 7, 6, 5, 4, 3, 24, 23, 21, 20, 18, 16, 13, 10, 9,
        8, 7, 6, 3, 2, 24, 23, 21, 19, 13, 12, 24, 16, 15,
    ]
    assert len(p1_sort_word) == 48 <= b_cap(24) == 49
    assert apply_word(p1, p1_sort_word) == list(range(24))

    # 5B. Hybrid family H_q (N = 72q + 6, q = 1, 2, 3):
    tile_zero_bridge = (2, -8, 6, 10)
    tile_high_bridge = (6, 6, -7, 2, 10)
    tile_6pair = (2, 8, -9, 6)

    for q in (1, 2, 3):
        gap = 12 * q
        s = gap + 1
        n = 6 * s
        t = 3 * s
        m = 6 * gap
        z6 = [r * s for r in range(6)]
        w = [None] * n
        for r in range(3):
            w[z6[r]] = z6[r] - t
        for r in range(3, 6):
            w[z6[r]] = z6[r] + t
        for r in range(6):
            base = r * s + 1
            types = (['G'] * q + ['P'] * q) if r % 2 == 0 else (['P'] * q + ['G'] * q)
            for b_idx, b_type in enumerate(types):
                u0 = base + 6 * b_idx
                if b_type == 'G':
                    for d in range(3):
                        w[u0 + d] = (u0 + 3 + d) - t
                        w[u0 + 3 + d] = (u0 + d) + t
                else:
                    for d in range(0, 6, 2):
                        w[u0 + d] = (u0 + d + 1) - t
                        w[u0 + d + 1] = (u0 + d) + t
        p_board = [x % n for x in w]
        assert list(minimum_lift(p_board)) == w
        assert [i for i in range(n) if (p_board[i] - i) % n == t] == z6
        d2_orig = sum(outgoing_counts(w))
        assert d2_orig == 1296 * q * q + 144 * q + 9
        bn, bm = b_cap(n), b_cap(m)

        # Defeats ALL C(6, 3) = 20 partitions of Z_6 even under middle-mark gathers:
        mlabs = [p_board[z] for z in z6]
        for s0 in combinations(range(6), 3):
            s1 = tuple(i for i in range(6) if i not in s0)
            u_w, b_s, _, _ = gather_scattered_pair(n, p_board, tuple(mlabs[i] for i in s0), tuple(mlabs[i] for i in s1), res_table)
            v_w, b_d, _, _ = gather_scattered_pair(n, list(range(n)), tuple(mlabs[i] for i in s0), tuple(mlabs[i] for i in s1), res_table)
            pos_d = {lab: idx for idx, lab in enumerate(b_d)}
            d2_m = sum(outgoing_counts(minimum_lift([pos_d[x] for x in b_s])))
            assert len(u_w) + len(v_w) + (d2_m + 2) // 3 >= 432 * q * q + 80 * q + 3 == bn + (8 * q - 1) > bn

        # Paid by alternate contiguous 6-block {1..6} subseteq I_0:
        rot = 1
        pc = [(p_board[(i + rot) % n] - rot) % n for i in range(n)]
        p_half = m // 2
        src_l = [pc[f_embed(m, (0, 0), i) % n] for i in range(m)]
        dst_l = [f_embed(m, (-p_half, p_half), i) % n for i in range(m)]
        pos_d = {lab: i for i, lab in enumerate(dst_l)}
        oc_alt = list(outgoing_counts(minimum_lift([pos_d[lab] for lab in src_l])))
        orig_sites = [(rot + 6 + i) % n for i in range(m)]
        pos_of_orig = {orig: i for i, orig in enumerate(orig_sites)}

        def emit_loc(off, lw):
            return [off + abs(mv) if mv > 0 else -(off + abs(mv)) for mv in lw]

        ch_pref = []
        for odd_r in (1, 3, 5):
            mp = pos_of_orig[z6[odd_r]]
            rem = q
            left_start = mp - 6 * q
            right_start = mp + 1
            while rem >= 2:
                ch_pref.extend(emit_loc(left_start, tile_6pair))
                left_start += 12
                ch_pref.extend(emit_loc(right_start + 6 * (rem - 2), tile_6pair))
                rem -= 2
            if rem == 1:
                bridge_tile = tile_zero_bridge if oc_alt[mp] == 0 else tile_high_bridge
                ch_pref.extend(emit_loc(mp - 6, bridge_tile))

        oc_cur = tuple(oc_alt)
        for mv in ch_pref:
            assert 1 <= abs(mv) <= m - 3
            oc_cur = step_code_linear(oc_cur, mv)
        ch_word = ch_pref + perfect_finish(list(oc_cur))
        assert len(ch_word) <= bm - 1
        mid_w = monotone_middle(m, ch_word, 0, (-p_half, p_half), exchange=False)
        parent_w = shift_word(mid_w, rot, n)
        assert len(parent_w) == 432 * q * q + 60 * q + 3 == bn - (12 * q + 1) <= bn
        assert apply_word(p_board, parent_w) == list(range(n))

    print("[PASS] Suite 5 (Smallest Witness P_1 N=24 & Hybrid Family H_q q=1..3): P_1=48<=49, H_q all-20-splits >= B_N+8q-1, alt-mark = B_N-(12q+1)")


def verify_suite_6_general_residue_guards_and_offsets():
    """Suite 6: Exact 0-guard vs guarded local offset & travel-clearance accounting."""
    expected_0guard = {
        (0, 0): 0, (0, 1): 2, (0, 2): 2,
        (1, 0): 2, (1, 1): 3, (1, 2): 1,
        (2, 0): 2, (2, 1): 1, (2, 2): 2,
    }
    expected_trail1 = {**expected_0guard, (1, 1): 2}

    def compute_table(g_lead, g_trail, d_val):
        res_out = {}
        for r1 in range(3):
            for r2 in range(3):
                if r1 == 0 and r2 == 0:
                    res_out[(0, 0)] = 2 * max(0, 3 - d_val)
                    continue
                w_tot = g_lead + (3 + r1 + r2) + g_trail
                moves = [s for i in range(1, w_tot - 2) for s in (i, -i)]

                def bfs_w(p0):
                    init = ['L'] * w_tot
                    init[p0], init[p0 + 1 + r1], init[p0 + 2 + r1 + r2] = 0, 1, 2
                    root = tuple(range(w_tot))
                    dist = {root: ()}
                    q = deque([root])
                    out = {}
                    while q:
                        u = q.popleft()
                        wd = dist[u]
                        st = [init[k] for k in u]
                        mp = [i for i, x in enumerate(st) if x != 'L']
                        if mp[2] - mp[0] == 2:
                            key = (mp[0], (st[mp[0]], st[mp[1]], st[mp[2]]))
                            if key not in out:
                                out[key] = wd
                        if len(wd) >= 5:
                            continue
                        for mv in moves:
                            s0 = abs(mv) - 1
                            lst = list(u)
                            lst[s0:s0 + 4] = [lst[s0 + 1], lst[s0 + 2], lst[s0 + 3], lst[s0]] if mv > 0 else \
                                             [lst[s0 + 3], lst[s0], lst[s0 + 1], lst[s0 + 2]]
                            vt = tuple(lst)
                            if vt not in dist:
                                dist[vt] = wd + (mv,)
                                q.append(vt)
                    return out

                src_t = bfs_w(g_lead)
                dst_t = bfs_w(g_trail)
                best = min(
                    len(ws) + len(dst_t[(cs_t, pi_s)])
                    + (cs_s - g_lead) + (g_trail + r1 + r2 - cs_t) - (r1 + r2)
                    + 2 * max(0, 3 - (d_val + (cs_s - g_lead) + (g_trail + r1 + r2 - cs_t)))
                    for (cs_s, pi_s), ws in src_t.items()
                    for (cs_t, pi_t) in dst_t
                    if pi_t == pi_s
                )
                res_out[(r1, r2)] = best
        return res_out

    # 1. With 0 exterior guards and d = 3, exact coupled excess matches expected_0guard (u_off = v_off = 0!):
    assert compute_table(0, 0, 3) == expected_0guard
    # 2. With 0 leading exterior guards, 1 trailing site (always internal whenever g1+g2 >= 3!), and d = 3, max excess is 2!
    assert compute_table(0, 1, 3) == expected_trail1
    assert max(expected_trail1.values()) == 2
    # 3. At d = 3, even adding 1 leading guard CANNOT drop (0, 2) or (2, 0) from 2 to 1 because doff = -2 incurs +4 shortfall!
    t_d3_guarded = compute_table(1, 2, 3)
    assert t_d3_guarded[(0, 2)] == 2 and t_d3_guarded[(2, 0)] == 2
    # 4. At d >= 5 with (g_lead=1, g_trail=2), all 6 off-diagonal pairs drop to 1 (matching unconstrained width-8 table)!
    t_d5_guarded = compute_table(1, 2, 5)
    assert t_d5_guarded == {
        (0, 0): 0, (0, 1): 1, (0, 2): 1,
        (1, 0): 1, (1, 1): 2, (1, 2): 1,
        (2, 0): 1, (2, 1): 1, (2, 2): 2,
    }
    print("[PASS] Suite 6 (General-Residue Local Offset & Guard-Site Accounting): 0-guard<=3, trail1<=2 at d>=3, guarded<=2 at d>=5")


def main():
    verify_suite_1_parent_wire_ranks()
    verify_suite_2_grand_affine_identity()
    verify_suite_3_positive_scattered_theorem()
    verify_suite_4_Bq_and_dual_remedies()
    verify_suite_5_Hq_and_P1()
    verify_suite_6_general_residue_guards_and_offsets()
    print("ALL AGY-17 DIVISIBLE-GAP SELECTION VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
