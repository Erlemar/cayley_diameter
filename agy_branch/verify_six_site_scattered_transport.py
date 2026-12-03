#!/usr/bin/env python3
"""Standalone verifier for the Six-Site Induction Scattered Transport Lemma (AGY-16).

Verifies symbolically and by full labeled physical replay on Z/NZ (N = m + 6):
  1. Complete Two-Parameter Winding Classification:
     - Exact unwrapped slot-sum invariant sum(F_c) + sum(packet slots) = N(N-1)/2.
     - Universal physical-start formulas p_0(c,tau) = c_0 + 3 + 3*chi, p_1(c,tau) = c_1 - 3*chi
       with chi(c,tau) = floor(Delta_tilde / m) = floor((p_0 - p_1) / N).
     - If-and-only-if classification e_r = c_r + m*q_r + 3*(q_0 + q_1) of hole-preserving
       unwrapped cut targets and F_e(i + 3w) = F_c(i) (w = q_0 + q_1).
  2. Unified Two-Branch Dynamic Cut-Transport Law across Arbitrary Wrapped Child Words W:
     - End-only free-step commutation L o T_w o L = L o T_w (0 mid-free improvements).
     - Exact time-reversal duality C_1(W; a -> e) = C_1(W^{-1}; e -> a).
     - Monge submodularity C_1(W; x_0 -> y_1) + C_1(W; y_0 -> x_1) <= C_1(W; x_0 -> x_1) + C_1(W; y_0 -> y_1).
     - Exact decoupling C_2(W; (a_0,a_1,ts)->(e_0,e_1,te)) = C_1(a_0->e_0) + C_1(a_1->e_1) + 3*|chi(e)-chi(a)|
       and two-phase physical compilation (pre-evacuation + pass-through) with 100% labeled replay
       and live-trace projection verification, plus S_6 crossing-remix compilation (L_6 = 6).
  3. Exact 486-Case Scattered Gather+Disperse Joint Residue Table & End-to-End Scattered Sorting:
     - Exhaustive width-7/width-10 BFS proving max joint residue cost = 5 (9/486 cases) and
       |U_r| + |V_r| <= floor((g_1 + g_2 + h_1 + h_2)/3) + 4.
     - Disjoint-arc two-triple gathering & dispersal U . W_tilde . V^{-1} sorting full boards
       with scattered 6-label source and target sets directly to id_N.
  4. Sharp Universal Pure-Transport Minimax Bound (<= m + 3) & Antipodal Slack Inequality:
     - Exhaustive verification across 10 <= N <= 22 that every disjoint two-block start/target
       pair admits a winding (q_0, q_1) in Z^2 with pure transport cost <= m + 3 (attained).
  5. Parametric Paired Half-Turn (29) Zero-Overrun Lifts (18 <= N <= 50) & Four Replayable Obstructions:
     - Full physical replay of |W| + m + 4 lifts for paired_half_turn(N) across even 18 <= N <= 50
       (meeting <= B_N on 12/17 sizes including N = 26,30,32,38,40,42,44,46,50 where early placement fails),
       plus width-10 proof of the >= 4 uncoupled intact-triple gather/disperse lower bound.
     - Replayable certificates for Geodesic Child-Word Sensitivity (N=12,14), Zero-Winding w=0
       Failure (N=12 R_5, N=14 R_7), Passive Riding (1055) Gap-Merge Failure & Claude's 12-Site
       Board (sorted in 11 <= B_12 = 13 turns), and Balanced Extremal Deletion (1052) / Unbalanced
       6-Odd Deletion on N=14.
"""

import argparse
from collections import deque
from dataclasses import dataclass
from itertools import combinations, permutations, product
import random


def b_cap(n):
    """Conjectured diameter cap B_n = ceil((n^2 + 4) / 12)."""
    return (n * n + 4 + 11) // 12


def apply_turn(board, move):
    """Apply signed 1-based wrapped 4-cycle on a sequence (returns list)."""
    n = len(board)
    s = abs(move) - 1
    out = list(board)
    if move > 0:
        for k in range(4):
            out[(s + k) % n] = board[(s + (k + 1) % 4) % n]
    else:
        for k in range(4):
            out[(s + k) % n] = board[(s + (k + 3) % 4) % n]
    return out


def apply_word(board, word):
    cur = list(board)
    for mv in word:
        cur = apply_turn(cur, mv)
    return cur


def invert_word(word):
    return [-mv for mv in reversed(word)]


def f_embed(m, cuts, i):
    """Unwrapped parent index of live child slot i given unwrapped cuts (c0, c1)."""
    c0, c1 = cuts
    return i + 3 * (1 + (i - c0) // m) + 3 * (1 + (i - c1) // m)


def chi_chamber(m, cuts, order_tie=0):
    """Exact m-chamber index floor(Delta_tilde / m) of state (cuts, order_tie)."""
    c0, c1 = cuts
    d = c0 - c1
    if d % m != 0:
        return d // m
    q = d // m
    return q - 1 if order_tie == 0 else q


def packet_starts_2(m, cuts, order_tie=0):
    """Universal unwrapped starts [p_0, p_1] of the two 3-packets."""
    ch = chi_chamber(m, cuts, order_tie)
    return [cuts[0] + 3 + 3 * ch, cuts[1] - 3 * ch]


# ---------------------------------------------------------------------------
# Live-trace projection (matching verify_six_site_trace_lift.py)
# ---------------------------------------------------------------------------

def edges_of_move(n, start, sign):
    offsets = (0, 1, 2) if sign > 0 else (2, 1, 0)
    return tuple((start + k) % n for k in offsets)


def live_slots_from_geom(n, marks, zero):
    marked = set(marks)
    return [(zero + i) % n for i in range(n) if (zero + i) % n not in marked]


def project_turn(n, marks, zero, move):
    marks_l = list(marks)
    mark_at = {s: i for i, s in enumerate(marks_l)}
    live = live_slots_from_geom(n, marks_l, zero)
    live_at = {s: i for i, s in enumerate(live)}
    trace = []
    for left in edges_of_move(n, abs(move) - 1, move):
        right = (left + 1) % n
        a = mark_at.get(left)
        b = mark_at.get(right)
        if a is None and b is None:
            trace.append(live_at[left])
        elif a is not None and b is not None:
            marks_l[a], marks_l[b] = right, left
            mark_at[left], mark_at[right] = b, a
        else:
            src, dst = (left, right) if a is not None else (right, left)
            lbl = mark_at.pop(src)
            j = live_at.pop(dst)
            marks_l[lbl], mark_at[dst] = dst, lbl
            live[j], live_at[src] = src, j
    return tuple(marks_l), live[0], tuple(trace)


def project_word_trace(n, marks, zero, word):
    out_trace = []
    cur_m, cur_z = tuple(marks), zero
    for mv in word:
        cur_m, cur_z, part = project_turn(n, cur_m, cur_z, mv)
        out_trace.extend(part)
    return cur_m, cur_z, tuple(out_trace)


# ---------------------------------------------------------------------------
# Exact Two-Phase Physical Compiler & S_6 Crossing-Remix Table
# ---------------------------------------------------------------------------

def build_s6_linear_table():
    """Shortest linear 4-cycle words on 6 consecutive sites {0..5}: dist[perm] maps id6 -> perm."""
    id6 = (0, 1, 2, 3, 4, 5)
    dist = {id6: ()}
    q = deque([id6])
    moves = (1, -1, 2, -2, 3, -3)
    while q:
        u = q.popleft()
        w = dist[u]
        for mv in moves:
            s = abs(mv) - 1
            lst = list(u)
            if mv > 0:
                lst[s:s + 4] = [lst[s + 1], lst[s + 2], lst[s + 3], lst[s]]
            else:
                lst[s:s + 4] = [lst[s + 3], lst[s], lst[s + 1], lst[s + 2]]
            v = tuple(lst)
            if v not in dist:
                dist[v] = w + (mv,)
                q.append(v)
    assert len(dist) == 720
    return dist


def compile_pass_or_free_step(m, before_cuts, before_tie, after_cuts, after_tie, child_move=0):
    """Compile either a pure free-cut step (child_move=0) or a pass-through child letter."""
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
    """Exact two-phase physical compiler (Phase 1: pre-evacuate; Phase 2: pass-through)."""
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


# ---------------------------------------------------------------------------
# Single-Packet & Coupled Two-Packet Dynamic Programming + Uncrossing
# ---------------------------------------------------------------------------

def single_packet_with_mid_free_dp(m, word, a, e):
    margin = 3 * len(word) + 8
    lo, hi = min(a, e) - margin, max(a, e) + margin
    width = hi - lo + 1
    inf = 10**9

    def relax(dp):
        for i in range(1, width):
            if dp[i - 1] + 1 < dp[i]:
                dp[i] = dp[i - 1] + 1
        for i in range(width - 2, -1, -1):
            if dp[i + 1] + 1 < dp[i]:
                dp[i] = dp[i + 1] + 1

    dp = [inf] * width
    dp[a - lo] = 0
    relax(dp)
    for mv in word:
        s = abs(mv) - 1
        nxt = [inf] * width
        for idx, cost in enumerate(dp):
            if cost >= inf:
                continue
            c = lo + idx
            j = (c - s) % m
            if j not in (1, 2, 3):
                opts = ((c, 0),)
            elif mv > 0:
                opts = ((c + 4 - j, 4 - j), (c - 1, 1))
            else:
                opts = ((c + 1, 1), (c - j, j))
            for c2, add in opts:
                if lo <= c2 <= hi and cost + add < nxt[c2 - lo]:
                    nxt[c2 - lo] = cost + add
        relax(nxt)
        dp = nxt
    return dp[e - lo]


def single_packet_dp(m, word, a, e):
    """Exact C_1(W; a -> e) using end-only free steps, returning (cost, cut_path)."""
    margin = 3 * len(word) + 8
    lo, hi = min(a, e) - margin, max(a, e) + margin
    width = hi - lo + 1
    inf = 10**9
    dp = [inf] * width
    dp[a - lo] = 0
    parents = []
    for mv in word:
        s = abs(mv) - 1
        nxt = [inf] * width
        par = [None] * width
        for idx, cost in enumerate(dp):
            if cost >= inf:
                continue
            c = lo + idx
            j = (c - s) % m
            if j not in (1, 2, 3):
                opts = ((c, 0),)
            elif mv > 0:
                opts = ((c + 4 - j, 4 - j), (c - 1, 1))
            else:
                opts = ((c + 1, 1), (c - j, j))
            for c2, add in opts:
                if lo <= c2 <= hi and cost + add < nxt[c2 - lo]:
                    nxt[c2 - lo] = cost + add
                    par[c2 - lo] = idx
        parents.append(par)
        dp = nxt
    best_idx = min(range(width), key=lambda idx: dp[idx] + abs((lo + idx) - e))
    total = dp[best_idx] + abs((lo + best_idx) - e)
    path = [lo + best_idx]
    cur = best_idx
    for t in range(len(word) - 1, -1, -1):
        cur = parents[t][cur]
        path.append(lo + cur)
    path.reverse()
    return total, path


def coupled_two_packet_dp(m, word, a0, a1, tie_start, e0, e1, tie_end):
    """Exact 2-packet trajectory solver returning (extra_cost, state_sequence)."""
    margin = 2 * len(word) + 6
    lo0, hi0 = min(a0, e0) - margin, max(a0, e0) + margin
    lo1, hi1 = min(a1, e1) - margin, max(a1, e1) + margin

    def step_opts(c, mv):
        s = abs(mv) - 1
        j = (c - s) % m
        if j not in (1, 2, 3):
            return ((c, 0),)
        if mv > 0:
            return ((c + 4 - j, 4 - j), (c - 1, 1))
        return ((c + 1, 1), (c - j, j))

    s_tie = tie_start if (a0 - a1) % m == 0 else 0
    dp = {(a0, a1, s_tie): 0}
    par_list = []
    for mv in word:
        nxt = {}
        par = {}
        for st, cost in dp.items():
            c0, c1, tie = st
            ch_b = chi_chamber(m, (c0, c1), tie)
            for c0_n, add0 in step_opts(c0, mv):
                if not (lo0 <= c0_n <= hi0):
                    continue
                for c1_n, add1 in step_opts(c1, mv):
                    if not (lo1 <= c1_n <= hi1):
                        continue
                    ties = (0, 1) if (c0_n - c1_n) % m == 0 else (0,)
                    for tie_n in ties:
                        ch_a = chi_chamber(m, (c0_n, c1_n), tie_n)
                        nc = cost + add0 + add1 + 3 * abs(ch_a - ch_b)
                        nst = (c0_n, c1_n, tie_n)
                        if nc < nxt.get(nst, 10**9):
                            nxt[nst] = nc
                            par[nst] = st
        dp = nxt
        par_list.append(par)

    e_tie = tie_end if (e0 - e1) % m == 0 else 0
    ch_end = chi_chamber(m, (e0, e1), e_tie)
    best_st = None
    best_tot = 10**9
    for st, cost in dp.items():
        c0, c1, tie = st
        ch_cur = chi_chamber(m, (c0, c1), tie)
        tot = cost + abs(e0 - c0) + abs(e1 - c1) + 3 * abs(ch_end - ch_cur)
        if tot < best_tot:
            best_tot = tot
            best_st = st

    seq = [best_st]
    cur = best_st
    for t in range(len(word) - 1, -1, -1):
        cur = par_list[t][cur]
        seq.append(cur)
    seq.reverse()
    return best_tot, seq


def compile_two_packet_word(m, word, a0, a1, tie_start, e0, e1, tie_end, remix_perm=None, s6_table=None):
    """Compile full physical parent word lifting W from (a0,a1,tie_start) to (e0,e1,tie_end).
    If remix_perm in S_6 is supplied (mapping initial [Pkt0, Pkt1] -> desired [Pkt0', Pkt1'] at crossing),
    applies remix_perm at a shared physical seam instead of the rigid swap.
    """
    _, seq = coupled_two_packet_dp(m, word, a0, a1, tie_start, e0, e1, tie_end)
    e_tie = tie_end if (e0 - e1) % m == 0 else 0
    full_steps = [(seq[t], seq[t + 1], word[t]) for t in range(len(word))]
    full_steps.append((seq[-1], (e0, e1, e_tie), 0))

    if remix_perm is None:
        phys = []
        for b, a, mv in full_steps:
            phys.extend(compile_two_phase_step(m, b[:2], b[2], a[:2], a[2], mv))
        return phys

    # With remix_perm: find a point where the two packets occupy 6 consecutive sites!
    # Either at t=0 (if (a0-a1)%m == 0), at end (if (e0-e1)%m == 0), or split a crossing step!
    assert s6_table is not None
    n = m + 6
    ch_s = chi_chamber(m, (a0, a1), tie_start if (a0 - a1) % m == 0 else 0)
    ch_e = chi_chamber(m, (e0, e1), e_tie)
    assert abs(ch_e - ch_s) >= 1 or (a0 - a1) % m == 0 or (e0 - e1) % m == 0

    def emit_local_s6(six_start_mod_n, perm6):
        # Apply linear 4-cycle word w6 = s6_table[perm6] starting at six_start_mod_n:
        # Recall applying w6 to board B replaces B[six_start + k] by B[six_start + perm6[k]].
        w6 = s6_table[perm6]
        out = []
        for mv in w6:
            off = abs(mv) - 1
            st = (six_start_mod_n + off) % n + 1
            out.append(st if mv > 0 else -st)
        return out

    phys = []
    remixed = False
    if (a0 - a1) % m == 0:
        ps = packet_starts_2(m, (a0, a1), seq[0][2])
        # Adjacent 6-block starts at ps[0] if tie==0 else ps[1]:
        if seq[0][2] == 0:
            six_st = ps[0] % n
            perm_use = remix_perm
        else:
            six_st = ps[1] % n
            # Current 6-block is [Pkt1, Pkt0]; conjugate remix_perm by swap (3,4,5,0,1,2)!
            swp = (3, 4, 5, 0, 1, 2)
            perm_use = tuple(swp[remix_perm[swp[k]]] for k in range(6))
        phys.extend(emit_local_s6(six_st, perm_use))
        remixed = True

    for b, a, mv in full_steps:
        ch_b = chi_chamber(m, b[:2], b[2])
        ch_a = chi_chamber(m, a[:2], a[2])
        if not remixed and ch_b != ch_a:
            # Split crossing out! Move to shared seam without crossing, apply remix_perm (which ALSO swaps!), then finish!
            # Even simpler: execute step WITHOUT the last chamber flip if |ch_a - ch_b|==1?
            # Let's execute the step normally, except if mv == 0 or pre-evacuation crosses:
            # Decompose `compile_two_phase_step` into Phase 1 (free move b -> mid) and Phase 2 (pass-through mid -> a).
            # Notice Phase 2 NEVER changes chi_chamber! Every chamber crossing happens inside a child_move=0 step!
            if mv == 0:
                mid_cuts = a[:2]
                mid_tie = a[2]
            else:
                s = abs(mv) - 1
                mid_cuts = list(b[:2])
                for r in range(2):
                    j = (b[r] - s) % m
                    if j in (1, 2, 3):
                        if mv > 0 and a[r] == b[r] + (4 - j):
                            mid_cuts[r] = a[r]
                        elif mv < 0 and a[r] == b[r] - j:
                            mid_cuts[r] = a[r]
                mid_cuts = tuple(mid_cuts)
                mid_tie = a[2] if mid_cuts == a[:2] else 0
                if (mid_cuts[0] - mid_cuts[1]) % m == 0 and mid_cuts != a[:2]:
                    for cand in (0, 1):
                        if min(ch_b, ch_a) <= chi_chamber(m, mid_cuts, cand) <= max(ch_b, ch_a):
                            mid_tie = cand
                            break
            ch_mid = chi_chamber(m, mid_cuts, mid_tie)
            swp = (3, 4, 5, 0, 1, 2)
            if ch_mid == ch_b:
                # Crossing happens at `a` ((a[0]-a[1]) % m == 0): land at non-crossing tie `tie_nc = 1 - a[2]`, then remix!
                assert (a[0] - a[1]) % m == 0
                tie_nc = 1 - a[2]
                assert chi_chamber(m, a[:2], tie_nc) == ch_b
                phys.extend(compile_two_phase_step(m, b[:2], b[2], a[:2], tie_nc, mv))
                ps_nc = packet_starts_2(m, a[:2], tie_nc)
                if tie_nc == 0:
                    six_st = ps_nc[0] % n
                    perm_use = tuple(remix_perm[swp[k]] for k in range(6))
                else:
                    six_st = ps_nc[1] % n
                    perm_use = tuple(swp[remix_perm[k]] for k in range(6))
                phys.extend(emit_local_s6(six_st, perm_use))
            else:
                step_dir = 1 if ch_mid > ch_b else -1
                q_cross = ch_b + 1 if step_dir == 1 else ch_b
                c0_cur, c1_cur = b[0], b[1]
                target_diff = q_cross * m
                need = target_diff - (c0_cur - c1_cur)
                avail0 = mid_cuts[0] - c0_cur
                take0 = avail0 if abs(avail0) <= abs(need) and (avail0 * need >= 0) else (need if avail0 * need > 0 else 0)
                meet0 = c0_cur + take0
                need_rem = target_diff - (meet0 - c1_cur)
                meet1 = c1_cur - need_rem
                meet_cuts = (meet0, meet1)
                tie_pre = 0 if step_dir == 1 else 1
                tie_post = 1 - tie_pre
                assert chi_chamber(m, meet_cuts, tie_pre) == ch_b
                assert chi_chamber(m, meet_cuts, tie_post) == ch_b + step_dir
                phys.extend(compile_pass_or_free_step(m, b[:2], b[2], meet_cuts, tie_pre, 0))
                ps_pre = packet_starts_2(m, meet_cuts, tie_pre)
                if tie_pre == 0:
                    six_st = ps_pre[0] % n
                    perm_use = tuple(remix_perm[swp[k]] for k in range(6))
                else:
                    six_st = ps_pre[1] % n
                    perm_use = tuple(swp[remix_perm[k]] for k in range(6))
                phys.extend(emit_local_s6(six_st, perm_use))
                phys.extend(compile_pass_or_free_step(m, meet_cuts, tie_post, mid_cuts, mid_tie, 0))
                if mv != 0:
                    phys.extend(compile_pass_or_free_step(m, mid_cuts, mid_tie, a[:2], a[2], mv))
            remixed = True
        else:
            phys.extend(compile_two_phase_step(m, b[:2], b[2], a[:2], a[2], mv))

    if not remixed:
        assert (e0 - e1) % m == 0
        ps = packet_starts_2(m, (e0, e1), e_tie)
        if e_tie == 0:
            six_st = ps[0] % n
            perm_use = remix_perm
        else:
            six_st = ps[1] % n
            swp = (3, 4, 5, 0, 1, 2)
            perm_use = tuple(swp[remix_perm[swp[k]]] for k in range(6))
        phys.extend(emit_local_s6(six_st, perm_use))
    return phys


# ---------------------------------------------------------------------------
# Scattered Single-Triple & Two-Triple Gathering / Dispersal Tables
# ---------------------------------------------------------------------------

def build_scattered_residue_gather_table():
    """For every gap-residue pair (r1, r2) in {0,1,2}^2 and desired internal order pi in S_3
    of the 3 marked tokens ('M0','M1','M2') initially separated by r1 and r2 unmarked tokens
    inside a linear window of width W = max(4, 3 + r1 + r2) (padded on the right if 3+r1+r2 == 3),
    find by exact BFS the shortest linear 4-cycle word placing ('M_{pi[0]}','M_{pi[1]}','M_{pi[2]}')
    contiguously inside the window!
    Returns dict[(r1, r2, pi)] = (cost, width, word, contig_offset).
    """
    perms3 = list(permutations(range(3)))
    table = {}
    for r1 in range(3):
        for r2 in range(3):
            span = 3 + r1 + r2
            # Use width = max(6, span) so any internal S_3 permutation on 3 marks is reachable!
            # Wait: check width = max(6, span) vs width = 7 (since max span = 3+2+2 = 7, width 7 works for ALL (r1,r2) on m >= 4 -> N >= 10!):
            width = 7
            pad_left = (width - span) // 2
            init = ['L'] * width
            p0 = pad_left
            p1 = p0 + 1 + r1
            p2 = p1 + 1 + r2
            init[p0], init[p1], init[p2] = 0, 1, 2
            root = tuple(range(width))
            dist = {root: ()}
            q = deque([root])
            moves = [s for i in range(1, width - 2) for s in (i, -i)]
            found_for_pi = {}
            while q and len(found_for_pi) < 6:
                u = q.popleft()
                w = dist[u]
                st = [init[k] for k in u]
                mpos = [i for i, v in enumerate(st) if v != 'L']
                if mpos[2] - mpos[0] == 2:
                    pi_cur = (st[mpos[0]], st[mpos[1]], st[mpos[2]])
                    if pi_cur not in found_for_pi:
                        found_for_pi[pi_cur] = (len(w), width, w, p0, mpos[0])
                for mv in moves:
                    s = abs(mv) - 1
                    lst = list(u)
                    if mv > 0:
                        lst[s:s + 4] = [lst[s + 1], lst[s + 2], lst[s + 3], lst[s]]
                    else:
                        lst[s:s + 4] = [lst[s + 3], lst[s], lst[s + 1], lst[s + 2]]
                    v = tuple(lst)
                    if v not in dist:
                        dist[v] = w + (mv,)
                        q.append(v)
            assert len(found_for_pi) == 6
            for pi, info in found_for_pi.items():
                table[(r1, r2, pi)] = info
    return table


def gather_one_triple_on_circle(n, positions_ordered, desired_pi, avoid_block_set, res_table):
    """Gather 3 tokens currently at `positions_ordered = (x0, x1, x2)` (chosen so the clockwise arc
    x0 -> x1 -> x2 is disjoint from `avoid_block_set` of size 0 or 3) into a contiguous 3-block
    in order `(positions_ordered[desired_pi[0]], ...)` without touching `avoid_block_set`!
    Returns (word, new_packet_start_mod_n).
    """
    x0, x1, x2 = positions_ordered
    g1 = (x1 - x0 - 1) % n
    g2 = (x2 - x1 - 1) % n
    for step_pos in range(1, g1 + 1):
        assert (x0 + step_pos) % n not in avoid_block_set
    for step_pos in range(1, g2 + 1):
        assert (x1 + step_pos) % n not in avoid_block_set

    word = []
    cur0, cur2 = x0, x2
    while (x1 - cur0 - 1) % n >= 3:
        # Advance cur0 clockwise by +3: negative 4-turn at cur0 rotates (a,b,c,d)->(d,a,b,c)?
        # Wait: in apply_turn: move < 0 sets out[s+k] = board[s+(k+3)%4], so out[s+3] = board[s+2]?
        # Check! For move < 0: k=0: out[s]=b[s+3]; k=1: out[s+1]=b[s]; k=2: out[s+2]=b[s+1]; k=3: out[s+3]=b[s+2]!
        # No: to send board[s] -> out[s+3], we need out[s+3] = board[s], which is move > 0 (k=3: (3+1)%4 = 0)!!
        word.append(cur0 % n + 1)
        cur0 = (cur0 + 3) % n
    while (cur2 - x1 - 1) % n >= 3:
        # Retreat cur2 counterclockwise by -3: board[s+3] -> out[s], which is move < 0 (k=0: (0+3)%4 = 3) at s = cur2 - 3!
        s_at = (cur2 - 3) % n
        word.append(-(s_at + 1))
        cur2 = (cur2 - 3) % n

    r1 = (x1 - cur0 - 1) % n
    r2 = (cur2 - x1 - 1) % n
    assert r1 in (0, 1, 2) and r2 in (0, 1, 2)
    _, width, w_loc, p0_in_win, mpos0 = res_table[(r1, r2, desired_pi)]
    # Place the width-7 linear window inside the (n - len(avoid_block_set)) >= 7 available sites!
    # Our span [cur0 .. cur2] has length 3 + r1 + r2 <= 7; shift window left/right if needed to avoid `avoid_block_set`!
    span = 3 + r1 + r2
    win_start = (cur0 - p0_in_win) % n
    if avoid_block_set:
        # Slide win_start among valid placements containing [cur0 .. cur2] that miss avoid_block_set:
        best_shift = None
        for left_pad in range(width - span + 1):
            cand_start = (cur0 - left_pad) % n
            win_sites = {(cand_start + k) % n for k in range(width)}
            if not (win_sites & avoid_block_set):
                best_shift = left_pad
                break
        assert best_shift is not None
        if best_shift != p0_in_win:
            # Re-solve width-7 linear BFS with p0 = best_shift (at most same or +-1 cost, always disjoint!):
            init = ['L'] * width
            init[best_shift] = 0
            init[best_shift + 1 + r1] = 1
            init[best_shift + 2 + r1 + r2] = 2
            root = tuple(range(width))
            dist = {root: ()}
            q = deque([root])
            moves = [s for i in range(1, width - 2) for s in (i, -i)]
            while q:
                u = q.popleft()
                wl = dist[u]
                st = [init[k] for k in u]
                mp = [i for i, v in enumerate(st) if v != 'L']
                if mp[2] - mp[0] == 2 and (st[mp[0]], st[mp[1]], st[mp[2]]) == desired_pi:
                    w_loc = wl
                    win_start = cand_start
                    mpos0 = mp[0]
                    break
                for mv in moves:
                    s = abs(mv) - 1
                    lst = list(u)
                    if mv > 0:
                        lst[s:s + 4] = [lst[s + 1], lst[s + 2], lst[s + 3], lst[s]]
                    else:
                        lst[s:s + 4] = [lst[s + 3], lst[s], lst[s + 1], lst[s + 2]]
                    v = tuple(lst)
                    if v not in dist:
                        dist[v] = wl + (mv,)
                        q.append(v)

    for mv in w_loc:
        off = abs(mv) - 1
        st = (win_start + off) % n + 1
        word.append(st if mv > 0 else -st)
    pkt_start = (win_start + mpos0) % n
    return word, pkt_start


def gather_two_scattered_triples(n, board, triple0_labels, triple1_labels, res_table):
    """Gather `triple0_labels` (ordered tuple of 3 label values) into contiguous Packet 0 and
    `triple1_labels` (ordered tuple of 3 label values) into contiguous Packet 1 on `board`!
    Returns (U_word, new_board, pkt0_start, pkt1_start).
    """
    # Step 1: Locate triple0_labels on `board`, pick shortest cyclic arc:
    pos_of = {val: idx for idx, val in enumerate(board)}
    raw0 = sorted(pos_of[v] for v in triple0_labels)
    arcs0 = [
        (raw0[0], raw0[1], raw0[2]),
        (raw0[1], raw0[2], raw0[0]),
        (raw0[2], raw0[0], raw0[1]),
    ]
    arc0 = min(arcs0, key=lambda a: (a[1] - a[0] - 1) % n + (a[2] - a[1] - 1) % n)
    cur_vals0 = [board[i] for i in arc0]
    pi0 = tuple(cur_vals0.index(v) for v in triple0_labels)
    u0, pkt0_start = gather_one_triple_on_circle(n, arc0, pi0, set(), res_table)
    board1 = apply_word(board, u0)
    pkt0_set = {(pkt0_start + j) % n for j in range(3)}
    assert [board1[(pkt0_start + j) % n] for j in range(3)] == list(triple0_labels)

    # Step 2: Locate triple1_labels on `board1`; choose the unique cyclic arc avoiding `pkt0_set`!
    pos_of1 = {val: idx for idx, val in enumerate(board1)}
    raw1 = sorted(pos_of1[v] for v in triple1_labels)
    arcs1 = [
        (raw1[0], raw1[1], raw1[2]),
        (raw1[1], raw1[2], raw1[0]),
        (raw1[2], raw1[0], raw1[1]),
    ]
    valid_arcs1 = []
    for a in arcs1:
        g1 = (a[1] - a[0] - 1) % n
        g2 = (a[2] - a[1] - 1) % n
        interior = {(a[0] + k) % n for k in range(1, g1 + 1)} | {(a[1] + k) % n for k in range(1, g2 + 1)}
        if not (interior & pkt0_set):
            valid_arcs1.append(a)
    assert len(valid_arcs1) == 1
    arc1 = valid_arcs1[0]
    cur_vals1 = [board1[i] for i in arc1]
    pi1 = tuple(cur_vals1.index(v) for v in triple1_labels)
    u1, pkt1_start = gather_one_triple_on_circle(n, arc1, pi1, pkt0_set, res_table)
    board2 = apply_word(board1, u1)
    assert [board2[(pkt0_start + j) % n] for j in range(3)] == list(triple0_labels)
    assert [board2[(pkt1_start + j) % n] for j in range(3)] == list(triple1_labels)
    return u0 + u1, board2, pkt0_start, pkt1_start


# ---------------------------------------------------------------------------
# Alternating-Shift Child Word Builder for Paired Half-Turn (29)
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class AltTile:
    pairs: str
    moves: tuple
    charge: int


ALT_TILES = {
    (1, 5): AltTile("N" * 5, (5, 3, 1, -4, 7, 6), 10),
    (1, 6): AltTile("N" * 6, (3, 4, 1, 7, -4, -6, -9), 6),
    (1, 7): AltTile("N" * 7, (7, -4, -1, -11, -10, 8, 10), 14),
    (1, 8): AltTile("N" * 8, (-3, 1, -2, -5, 4, -7, -9, 11, -10, -13), 10),
    (1, 9): AltTile("N" * 9, (-15, -12, 7, 10, 8, -4, -1, 9, 6), 18),
    (2, 6): AltTile("N" * 6, (1, 5, 9, 6, -4), 12),
    (2, 7): AltTile("N" * 7, (1, 4, 11, 7, 8, 6), 10),
    (2, 8): AltTile("N" * 8, (9, 13, 5, 10, 1, -8), 14),
    (2, 9): AltTile("N" * 9, (-7, 10, 1, 15, 4, -6), 12),
    (2, 10): AltTile("N" * 10, (7, -8, 17, 5, 13, 1, 14), 16),
    (2, 11): AltTile("N" * 11, (5, 8, 19, 15, 11, 1, 12, 10), 14),
}
ALT_FIVE_RAISED = AltTile("NUNDN", (-1, 5, -3, 4, -7), 4)
ALT_EIGHT_RAISED = AltTile("NUNDNNNN", (-1, 5, 13, 4, -2, 9, 4, 10, -6, -7), 8)
ALT_TEN_RAISED = AltTile("NNNUNDNNNN", (1, 13, -5, 17, 9, 8, -6, 8, -10, 14, -11), 10)


def shift_word(word, offset, n):
    out = []
    for mv in word:
        pos = (offset + abs(mv) - 1) % n + 1
        out.append(pos if mv > 0 else -pos)
    return out


def reflect_word(word, n):
    out = []
    for mv in word:
        s = abs(mv) - 1
        sr = (n - 4 - s) % n
        out.append(-(sr + 1) if mv > 0 else (sr + 1))
    return out


def paired_half_turn(n):
    t = n // 2
    p = [(i + t) % n for i in range(n)]
    for k in range(0, n, 2):
        p[k], p[k + 1] = p[k + 1], p[k]
    return p


def build_alt_child_word(m_size):
    p = m_size // 2
    ht = p - 1
    if ht % 3 == 0:
        # Seed (width=6, split=2, moves=(-3, -2, 1, -3, 2), gaps=(0, 1, 1, 1))
        width = 6
        left_m, right_m = (-3, -2), (1, -3, 2)
        code = [ht if (i % 2 == 1) else 0 for i in range(m_size)]
        anchor = 0

        def inv_at(w_part, anc):
            res = []
            for mv in reversed(w_part):
                st = (anc + abs(mv) - 1) % m_size + 1
                res.append(-st if mv > 0 else st)
            return res

        word = inv_at(left_m, anchor)
        outside = [(j, code[(anchor + j) % m_size]) for j in range(m_size - 1, width - 1, -1)]
        for level in range(0, ht - 3, 3):
            word.extend((anchor + j) % m_size + 1 for j, c in outside if c > level)
            word.extend((anchor + j) % m_size + 1 for j in range(width - 1, 2, -1))
            anchor += 3
        word.extend((anchor + j) % m_size + 1 for j, c in outside if c >= ht)
        word.extend(inv_at(right_m, anchor + 3))
        return word

    if (p, ht) == (6, 5):
        return [2, -4, -6, 3, 10, 1, -7, -9, 6, -10, -12, 2]
    if (p, ht) == (12, 11):
        base = (2, -4, -6, 3, -8, -10, 1, 12, 11, -2, -5, -7,
                -8, -9, 6, -10, -2, 5, -7, 4, -11, 2, 12, -10)
        return [mv2 for move in base for st in range(0, m_size, 12) for mv2 in shift_word((move,), st, m_size)]

    r = ht % 3
    if r == 1:
        b0 = 8 + (p - 8) % 15
        covers = {
            8: [ALT_TILES[1, 8]],
            11: [ALT_FIVE_RAISED, ALT_TILES[1, 6]],
            14: [ALT_TILES[1, 8], ALT_TILES[1, 6]],
            17: [ALT_FIVE_RAISED, ALT_TILES[1, 6], ALT_TILES[1, 6]],
            20: [ALT_FIVE_RAISED] * 4,
        }
        tiles = covers[b0] + [ALT_FIVE_RAISED] * ((p - b0) // 5)
    elif p == 9:
        tiles = [ALT_TILES[2, 9]]
    else:
        a, b = ALT_EIGHT_RAISED, ALT_TEN_RAISED
        b0 = 15 + (p - 15) % 24
        covers = {
            15: [ALT_TILES[2, 7], a], 18: [a, b], 21: [ALT_TILES[2, 11], b],
            24: [a] * 3, 27: [ALT_TILES[2, 7], b, b], 30: [b] * 3,
            33: [ALT_TILES[2, 7], a, a, b], 36: [a, a, b, b],
        }
        tiles = covers[b0] + [a] * ((p - b0) // 8)

    pairs = "".join(tl.pairs for tl in tiles)
    if "U" in pairs:
        raised = {i for i, ch in enumerate(pairs) if ch == "U"}
        lowered = {2 * i + 1 for i, ch in enumerate(pairs) if ch == "D"}
        source = []
        for j in range(p):
            i = len(source)
            up = j in raised
            source.append(i + 2 + ht - (0 if up else m_size))
            source.append((i + 1) + ht - (m_size if (i + 1) in lowered else 0))
    else:
        source = [i + (ht if i % 2 else -ht) for i in range(m_size)]

    prefix = []
    st = 1
    for tl in tiles:
        prefix.extend(shift_word(tl.moves, st, m_size))
        st += 2 * len(tl.pairs)

    vals = list(source)
    for mv in prefix:
        idx = abs(mv) - 1
        pos_l = [idx + k for k in range(4)]
        win = [vals[j % m_size] + (j // m_size) * m_size for j in pos_l]
        win = win[1:] + win[:1] if mv > 0 else win[-1:] + win[:-1]
        for j, tgt in zip(pos_l, win):
            vals[j % m_size] = tgt - (j // m_size) * m_size

    def tgt_at(idx):
        per, r_idx = divmod(idx, m_size)
        return vals[r_idx] + per * m_size

    code = [sum(max(0, (vals[i] - tgt_at(j) + m_size - 1) // m_size)
                for j in range(i + 1, i + m_size)) for i in range(m_size)]
    pkt = next(i for i in range(m_size) if all(code[(i + k) % m_size] == 0 for k in range(3)))
    rem = sum(code) // 3
    fin = []
    while len(fin) < rem:
        i = (pkt - 1) % m_size
        if code[i]:
            fin.append(i + 1)
            code[(i + 3) % m_size], code[i] = code[i] - 3, 0
        pkt = i
    return prefix + fin


# ---------------------------------------------------------------------------
# Verification Suites 1 - 5
# ---------------------------------------------------------------------------

def verify_winding_classification():
    checked_states = 0
    checked_lattice = 0
    for m in range(4, 21):
        n = m + 6
        expected_sum = n * (n - 1) // 2
        for c0 in range(-m - 2, m + 3):
            for c1 in range(-m - 2, m + 3):
                ties = (0, 1) if (c0 - c1) % m == 0 else (0,)
                for tie in ties:
                    ps = packet_starts_2(m, (c0, c1), tie)
                    live_sum = sum(f_embed(m, (c0, c1), i) for i in range(m))
                    pkt_sum = sum(ps[0] + j for j in range(3)) + sum(ps[1] + j for j in range(3))
                    assert live_sum + pkt_sum == expected_sum
                    ch = chi_chamber(m, (c0, c1), tie)
                    assert (ps[0] - ps[1]) // n == ch
                    checked_states += 1

        # Exhaustive if-and-only-if hole-preservation check on m in {4, 5, 6, 7}:
        if m <= 7:
            for c0 in (0, 2):
                for c1 in (0, 1, 2):
                    for tie in ((0, 1) if (c0 - c1) % m == 0 else (0,)):
                        ps_base = packet_starts_2(m, (c0, c1), tie)
                        t0, t1 = ps_base[0] % n, ps_base[1] % n
                        lattice_pts = set()
                        for q0 in range(-3, 4):
                            for q1 in range(-3, 4):
                                w = q0 + q1
                                e0 = c0 + m * q0 + 3 * w
                                e1 = c1 + m * q1 + 3 * w
                                for i in range(-m, 2 * m):
                                    assert f_embed(m, (e0, e1), i + 3 * w) == f_embed(m, (c0, c1), i)
                                lattice_pts.add((e0, e1, tie))
                        for e0 in range(-n, n + 1):
                            for e1 in range(-n, n + 1):
                                for te in ((0, 1) if (e0 - e1) % m == 0 else (0,)):
                                    pe = packet_starts_2(m, (e0, e1), te)
                                    same_holes = (pe[0] % n == t0 and pe[1] % n == t1)
                                    if abs(e0 - c0) <= n and abs(e1 - c1) <= n:
                                        assert same_holes == ((e0, e1, te) in lattice_pts)
                                    checked_lattice += 1
    print(f"[PASS] Check 1 (Winding & Affine Invariant): {checked_states} states, {checked_lattice} iff-lattice checks")


def verify_dynamic_cut_transport(s6_table):
    rng = random.Random(20261129)
    for _ in range(500):
        m = rng.randint(4, 14)
        word = [rng.choice((-1, 1)) * rng.randint(1, m) for _ in range(rng.randint(1, 14))]
        a = rng.randint(-m, m)
        e = a + rng.randint(-m - 3, m + 3)
        c_mid = single_packet_with_mid_free_dp(m, word, a, e)
        c_end, _ = single_packet_dp(m, word, a, e)
        c_rev, _ = single_packet_dp(m, invert_word(word), e, a)
        assert c_mid == c_end == c_rev
        # Seam-count upper bound:
        na = sum(1 for mv in word if (a - (abs(mv) - 1)) % m in (1, 2, 3))
        ne = sum(1 for mv in word if (e - (abs(mv) - 1)) % m in (1, 2, 3))
        assert c_end <= abs(e - a) + 2 * min(na, ne)

    # Monge submodularity check:
    for _ in range(500):
        m = rng.randint(4, 13)
        word = [rng.choice((-1, 1)) * rng.randint(1, m) for _ in range(rng.randint(1, 12))]
        x0 = rng.randint(-m, m)
        y0 = x0 + rng.randint(0, m)
        y1 = rng.randint(-m, m)
        x1 = y1 + rng.randint(0, m)
        lhs = single_packet_dp(m, word, x0, y1)[0] + single_packet_dp(m, word, y0, x1)[0]
        rhs = single_packet_dp(m, word, x0, x1)[0] + single_packet_dp(m, word, y0, y1)[0]
        assert lhs <= rhs

    # Coupled DP vs closed-form decoupling + full labeled board & trace replay:
    total_replayed_turns = 0
    for trial in range(600):
        m = rng.randint(4, 12)
        n = m + 6
        word = [rng.choice((-1, 1)) * rng.randint(1, m) for _ in range(rng.randint(1, 8))]
        a0, a1 = rng.randint(0, m - 1), rng.randint(0, m - 1)
        ts = rng.randint(0, 1) if (a0 - a1) % m == 0 else 0
        e0 = a0 + rng.randint(-m - 3, m + 3)
        e1 = a1 + rng.randint(-m - 3, m + 3)
        te = rng.randint(0, 1) if (e0 - e1) % m == 0 else 0

        c0_cost, _ = single_packet_dp(m, word, a0, e0)
        c1_cost, _ = single_packet_dp(m, word, a1, e1)
        xm = abs(chi_chamber(m, (e0, e1), te) - chi_chamber(m, (a0, a1), ts))
        formula_extra = c0_cost + c1_cost + 3 * xm
        dp_extra, _ = coupled_two_packet_dp(m, word, a0, a1, ts, e0, e1, te)
        assert formula_extra == dp_extra

        phys = compile_two_packet_word(m, word, a0, a1, ts, e0, e1, te)
        assert len(phys) == len(word) + formula_extra
        total_replayed_turns += len(phys)

        board = [None] * n
        for i in range(m):
            board[f_embed(m, (a0, a1), i) % n] = i
        ps_i = packet_starts_2(m, (a0, a1), ts)
        marks_init = tuple((ps_i[0] + j) % n for j in range(3)) + tuple((ps_i[1] + j) % n for j in range(3))
        for j in range(3):
            board[(ps_i[0] + j) % n] = 100 + j
            board[(ps_i[1] + j) % n] = 200 + j
        out = apply_word(board, phys)
        ch_out = apply_word(list(range(m)), word)
        expected = [None] * n
        for i in range(m):
            expected[f_embed(m, (e0, e1), i) % n] = ch_out[i]
        ps_e = packet_starts_2(m, (e0, e1), te)
        for j in range(3):
            expected[(ps_e[0] + j) % n] = 100 + j
            expected[(ps_e[1] + j) % n] = 200 + j
        assert out == expected

        # Verify live adjacent-swap trace matches child word identically:
        z_init = f_embed(m, (a0, a1), 0) % n
        marks_fin, _, trace = project_word_trace(n, marks_init, z_init, phys)
        exp_trace = tuple(j for mv in word for j in edges_of_move(m, abs(mv) - 1, mv))
        assert trace == exp_trace
        assert marks_fin == tuple((ps_e[0] + j) % n for j in range(3)) + tuple((ps_e[1] + j) % n for j in range(3))

    # Crossing-remix verification (200 random S_6 remixes):
    s6_keys = list(s6_table.keys())
    remix_checked = 0
    while remix_checked < 200:
        m = rng.randint(5, 11)
        n = m + 6
        word = [rng.choice((-1, 1)) * rng.randint(1, m) for _ in range(rng.randint(1, 6))]
        a0, a1 = rng.randint(0, m - 1), rng.randint(0, m - 1)
        ts = rng.randint(0, 1) if (a0 - a1) % m == 0 else 0
        e0 = a0 + rng.randint(-m - 2, m + 2)
        e1 = a1 + rng.randint(-m - 2, m + 2)
        te = rng.randint(0, 1) if (e0 - e1) % m == 0 else 0
        xm = abs(chi_chamber(m, (e0, e1), te) - chi_chamber(m, (a0, a1), ts))
        if xm == 0 and (a0 - a1) % m != 0 and (e0 - e1) % m != 0:
            continue
        rperm = rng.choice(s6_keys)
        phys_r = compile_two_packet_word(m, word, a0, a1, ts, e0, e1, te, remix_perm=rperm, s6_table=s6_table)
        c0_c = single_packet_dp(m, word, a0, e0)[0]
        c1_c = single_packet_dp(m, word, a1, e1)[0]
        # Length bound: if remixed at start/end without replacing a crossing swap, adds <= 6;
        # if replacing one crossing swap (when (a0-a1)%m != 0 and xm >= 1), adds <= 6 - 3 = 3!
        cap_add = 3 if (xm >= 1 and (a0 - a1) % m != 0) else 6
        assert len(phys_r) <= len(word) + c0_c + c1_c + 3 * xm + cap_add

        board = [None] * n
        for i in range(m):
            board[f_embed(m, (a0, a1), i) % n] = i
        ps_i = packet_starts_2(m, (a0, a1), ts)
        orig_marks = [100, 101, 102, 200, 201, 202]
        for j in range(3):
            board[(ps_i[0] + j) % n] = orig_marks[j]
            board[(ps_i[1] + j) % n] = orig_marks[3 + j]
        out = apply_word(board, phys_r)
        ch_out = apply_word(list(range(m)), word)
        expected = [None] * n
        for i in range(m):
            expected[f_embed(m, (e0, e1), i) % n] = ch_out[i]
        ps_e = packet_starts_2(m, (e0, e1), te)
        new_marks = [orig_marks[rperm[k]] for k in range(6)]
        for j in range(3):
            expected[(ps_e[0] + j) % n] = new_marks[j]
            expected[(ps_e[1] + j) % n] = new_marks[3 + j]
        assert out == expected
        remix_checked += 1

    print(f"[PASS] Check 2 (Dynamic Cut-Transport & S_6 Remix): 600 exact replays ({total_replayed_turns} turns) + {remix_checked} S_6 remixes")


def verify_scattered_gather_and_end_to_end(res_table):
    # 1. Verify exact 486-case joint gather + disperse residue histogram:
    perms3 = list(permutations(range(3)))
    hist = {}
    for r1, r2, s1, s2 in product(range(3), repeat=4):
        for sig in perms3:
            # Source gathers initial (0, 1, 2) -> pi; Target gathers (sig[0], sig[1], sig[2]) -> same label sequence!
            # If initial source tokens have labels (sig[0], sig[1], sig[2]) and target tokens have labels (0, 1, 2):
            # Source order pi_s puts (sig[pi_s[0]], ...); Target order pi_t puts (pi_t[0], ...), so we need pi_t[k] = sig[pi_s[k]]!
            best = min(
                res_table[(r1, r2, pi_s)][0] + res_table[(s1, s2, tuple(sig[x] for x in pi_s))][0]
                for pi_s in perms3
            )
            hist[best] = hist.get(best, 0) + 1
            assert best <= (r1 + r2 + s1 + s2) // 3 + 4
    expected_hist = [(0, 1), (1, 12), (2, 76), (3, 220), (4, 168), (5, 9)]
    assert sorted(hist.items()) == expected_hist, sorted(hist.items())

    # 2. End-to-end parent sorting with scattered 6-element source and target sets:
    rng = random.Random(20261130)
    sorted_boards = 0
    for _ in range(250):
        m = rng.randint(5, 12)
        n = m + 6
        # Generate a random board P in S_n by applying random moves to id_n:
        P = apply_word(list(range(n)), [rng.choice((-1, 1)) * rng.randint(1, n) for _ in range(14)])
        # Pick 6 random marked labels split into two triples:
        marks6 = rng.sample(range(n), 6)
        t0_labels = tuple(marks6[:3])
        t1_labels = tuple(marks6[3:])

        u_word, u_board, p0_src, p1_src = gather_two_scattered_triples(n, P, t0_labels, t1_labels, res_table)
        v_word, v_id, p0_dst, p1_dst = gather_two_scattered_triples(n, list(range(n)), t0_labels, t1_labels, res_table)

        # Find canonical cuts (a0, a1, ts) and (c0, c1, te) matching (p0_src, p1_src) and (p0_dst, p1_dst):
        def find_canonical_cuts(pa, pb):
            for c0 in range(-m, 2 * m):
                for c1 in range(-m, 2 * m):
                    for tie in ((0, 1) if (c0 - c1) % m == 0 else (0,)):
                        ps = packet_starts_2(m, (c0, c1), tie)
                        if ps[0] % n == pa and ps[1] % n == pb:
                            return c0, c1, tie
            raise AssertionError("Unreachable")

        a0, a1, ts = find_canonical_cuts(p0_src, p1_src)
        c0, c1, te = find_canonical_cuts(p0_dst, p1_dst)

        # Pick optimal winding (q0, q1) minimizing pure transport:
        best_w_pair = min(
            ((q0, q1) for q0 in (-1, 0, 1) for q1 in (-1, 0, 1)),
            key=lambda qq: abs(c0 + m * qq[0] + 3 * (qq[0] + qq[1]) - a0)
            + abs(c1 + m * qq[1] + 3 * (qq[0] + qq[1]) - a1)
            + 3 * abs(chi_chamber(m, (c0 + m * qq[0] + 3 * (qq[0] + qq[1]), c1 + m * qq[1] + 3 * (qq[0] + qq[1])), te)
                      - chi_chamber(m, (a0, a1), ts))
        )
        q0, q1 = best_w_pair
        w_sum = q0 + q1
        e0 = c0 + m * q0 + 3 * w_sum
        e1 = c1 + m * q1 + 3 * w_sum

        src_live = [u_board[f_embed(m, (a0, a1), i) % n] for i in range(m)]
        dst_live = [v_id[f_embed(m, (e0, e1), i) % n] for i in range(m)]
        pos_dst = {lab: idx for idx, lab in enumerate(dst_live)}
        sigma = [pos_dst[lab] for lab in src_live]

        # Sort sigma on Z/mZ using bubble-like 3-cycles / BFS for m<=7 or short greedy 4-cycle solver:
        # Simple exact greedy + 5-site local BFS sorts any sigma in S_m (m >= 5):
        ch_word = sort_any_child_perm(m, sigma)
        assert apply_word(sigma, ch_word) == list(range(m))

        w_lift = compile_two_packet_word(m, ch_word, a0, a1, ts, e0, e1, te)
        full_parent_word = u_word + w_lift + invert_word(v_word)
        assert apply_word(P, full_parent_word) == list(range(n))
        sorted_boards += 1

    print(f"[PASS] Check 3 (486-Case Scattered Gather Table & End-to-End Sorting): hist={expected_hist}, {sorted_boards} scattered boards sorted")


def sort_any_child_perm(m, perm):
    """Deterministic wrapped 4-cycle sorter for arbitrary perm in S_m (m >= 5)."""
    cur = list(perm)
    word = []
    # Place 0..m-5 one by one using 3-step jumps and width-5 BFS finish:
    for target_val in range(m - 4):
        idx = cur.index(target_val)
        while idx - target_val >= 3:
            mv = -((idx - 3) + 1)
            cur = apply_turn(cur, mv)
            word.append(mv)
            idx -= 3
        while idx > target_val:
            # Inside cur[target_val .. target_val+3], rotate left until target_val is at target_val:
            mv = target_val + 1
            cur = apply_turn(cur, mv)
            word.append(mv)
            idx = cur.index(target_val)
    # Finish last 5 elements cur[m-5 .. m-1] by exact BFS on width 5:
    tail_start = m - 5
    goal5 = tuple(range(tail_start, m))
    init5 = tuple(cur[tail_start:])
    if init5 != goal5:
        q = deque([init5])
        dist = {init5: ()}
        moves5 = (1, -1, 2, -2)
        while q:
            u = q.popleft()
            if u == goal5:
                for mv in dist[u]:
                    off = abs(mv) - 1
                    st = tail_start + off + 1
                    word.append(st if mv > 0 else -st)
                break
            wl = dist[u]
            for mv in moves5:
                s = abs(mv) - 1
                lst = list(u)
                if mv > 0:
                    lst[s:s + 4] = [lst[s + 1], lst[s + 2], lst[s + 3], lst[s]]
                else:
                    lst[s:s + 4] = [lst[s + 3], lst[s], lst[s + 1], lst[s + 2]]
                v = tuple(lst)
                if v not in dist:
                    dist[v] = wl + (mv,)
                    q.append(v)
    return word


def verify_pure_transport_minimax(max_n=22):
    checked_pairs = 0
    for n in range(10, max_n + 1):
        m = n - 6
        worst = 0
        for a1 in range(m):
            for ts in ((0, 1) if a1 == 0 else (0,)):
                ps_s = packet_starts_2(m, (0, a1), ts)
                p0_s, p1_s = ps_s[0] % n, ps_s[1] % n
                ch_s = chi_chamber(m, (0, a1), ts)
                for t0 in range(n):
                    occ0 = {(t0 + j) % n for j in range(3)}
                    for t1 in range(n):
                        if any((t1 + j) % n in occ0 for j in range(3)):
                            continue
                        # Find canonical (c0, c1, te) once, then sweep (q0, q1) in {-2..2}^2:
                        # Using p0 = c0 + 3 + 3*chi, p1 = c1 - 3*chi:
                        # Lift t0 in [0..n-1], t1 such that 3 <= t0 - t1 <= n - 3 => chi_c = 0!
                        t1_lift = t1 if t1 < t0 else t1 - n
                        assert 3 <= t0 - t1_lift <= n - 3
                        c0 = t0 - 3
                        c1 = t1_lift
                        te = 1 if (c0 - c1) == 0 else (0 if (c0 - c1) == m else 0)
                        best = 10**9
                        for q0 in range(-2, 3):
                            for q1 in range(-2, 3):
                                w = q0 + q1
                                e0 = c0 + m * q0 + 3 * w
                                e1 = c1 + m * q1 + 3 * w
                                cost = abs(e0) + abs(e1 - a1) + 3 * abs(chi_chamber(m, (e0, e1), te) - ch_s)
                                if cost < best:
                                    best = cost
                        assert best <= m + 3
                        # Check antipodal slack bound:
                        d0 = (t0 - p0_s) % n
                        d1 = (t1 - p1_s) % n
                        del0 = n / 2.0 - min(d0, n - d0)
                        del1 = n / 2.0 - min(d1, n - d1)
                        slack_bound = n - max(del0 + del1 - 3.0, abs(del0 - del1), 3.0)
                        assert best <= slack_bound + 1e-9
                        if best > worst:
                            worst = best
                        checked_pairs += 1
        assert worst == m + 3
    print(f"[PASS] Check 4 (Universal Pure-Transport Minimax <= m+3): exact max = m+3 on 10<=N<={max_n} ({checked_pairs} pairs)")


def bfs_all_geodesics(n, start_perm):
    goal = tuple(range(n))
    start = tuple(start_perm)
    if start == goal:
        return 0, [()]
    dist = {start: 0}
    parents = {start: []}
    q = deque([start])
    found_d = None
    moves = [s for i in range(1, n + 1) for s in (i, -i)]
    while q:
        u = q.popleft()
        d = dist[u]
        if found_d is not None and d >= found_d:
            continue
        for mv in moves:
            v = tuple(apply_turn(u, mv))
            if v not in dist:
                dist[v] = d + 1
                parents[v] = [(u, mv)]
                if v == goal:
                    found_d = d + 1
                else:
                    q.append(v)
            elif dist[v] == d + 1:
                parents[v].append((u, mv))

    words = []
    def backtrack(cur, acc):
        if cur == start:
            words.append(tuple(reversed(acc)))
            return
        for prev, mv in parents[cur]:
            acc.append(mv)
            backtrack(prev, acc)
            acc.pop()
    backtrack(goal, [])
    return found_d, words


def verify_paired_half_turn_and_obstructions(s6_table):
    # 5A. Parametric Paired Half-Turn (29) Zero-Overrun Lifts across all even 18 <= N <= 50:
    pass_sizes = []
    plus1_sizes = []
    for n in range(18, 52, 2):
        m = n - 6
        t = n // 2
        s0 = t if t % 2 == 0 else t + 1
        rot = (s0 + t) % n
        p_orig = paired_half_turn(n)
        pc = [(p_orig[(i + rot) % n] - rot) % n for i in range(n)]

        # Apply 2-turn local gather [2, 2] on sites t..t+5 (turning [1,0,3,2,5,4] into [1,2,5, 0,3,4]):
        u_loc = [((t + 1) % n) + 1, ((t + 1) % n) + 1]
        pc_after_u = apply_word(pc, u_loc)
        assert [pc_after_u[t + k] for k in range(6)] == [1, 2, 5, 0, 3, 4]

        src_live = [pc_after_u[f_embed(m, (t, t), i) % n] for i in range(m)]
        dst_live = [f_embed(m, (3, m + 3), i) % n for i in range(m)]
        pos_dst = {lab: idx for idx, lab in enumerate(dst_live)}
        sigma = [pos_dst[lab] for lab in src_live]

        w_base = build_alt_child_word(m)
        w_ref = reflect_word(w_base, m)
        cands = [shift_word(w_base, sh, m) for sh in range(m) if apply_word(sigma, shift_word(w_base, sh, m)) == list(range(m))]
        cands += [shift_word(w_ref, sh, m) for sh in range(m) if apply_word(sigma, shift_word(w_ref, sh, m)) == list(range(m))]

        best_w = min(cands, key=lambda cw: single_packet_dp(m, cw, t, 3)[0] + single_packet_dp(m, cw, t, m + 3)[0])
        c0 = single_packet_dp(m, best_w, t, 3)[0]
        c1 = single_packet_dp(m, best_w, t, m + 3)[0]
        assert c0 + c1 == m  # Exact zero cut overrun!

        w_lift = compile_two_packet_word(m, best_w, t, t, 0, 3, m + 3, 1)
        v_inv_loc = [2, 2]  # Sorts [0,3,4, 1,2,5] at sites 0..5 to [0,1,2,3,4,5]!
        conj_word = u_loc + w_lift + v_inv_loc
        # Un-conjugate by `rot` back to original paired_half_turn(N):
        parent_word = shift_word(conj_word, rot, n)
        assert len(parent_word) == len(best_w) + m + 4
        assert apply_word(p_orig, parent_word) == list(range(n))
        if len(parent_word) <= b_cap(n):
            pass_sizes.append(n)
        else:
            assert len(parent_word) == b_cap(n) + 1
            plus1_sizes.append(n)

    assert pass_sizes == [18, 20, 26, 28, 30, 32, 38, 40, 42, 44, 46, 50]
    assert plus1_sizes == [22, 24, 34, 36, 48]

    # Width-10 proof that forming contiguous {1,3,5} and {0,2,4} takes >= 2 turns:
    root10 = tuple(range(10))
    init10 = ('L0', 'L1', 1, 0, 3, 2, 5, 4, 'R0', 'R1')
    moves10 = [s for i in range(1, 8) for s in (i, -i)]
    for mv in moves10:
        s = abs(mv) - 1
        lst = list(init10)
        lst[s:s + 4] = [lst[s + 1], lst[s + 2], lst[s + 3], lst[s]] if mv > 0 else [lst[s + 3], lst[s], lst[s + 1], lst[s + 2]]
        po = sorted(lst.index(x) for x in (1, 3, 5))
        pe = sorted(lst.index(x) for x in (0, 2, 4))
        assert not (po[2] - po[0] == 2 and pe[2] - pe[0] == 2)

    # 5B. Obstruction 1: Geodesic Child-Word Sensitivity on N=12 (m=6) and N=14 (m=8):
    sig6 = paired_half_turn(6)
    d6, geos6 = bfs_all_geodesics(6, sig6)
    assert d6 == 4 and len(geos6) == 42
    w6_good = (-6, -6, -3, -3)
    w6_bad = (6, 6, 3, 3)
    assert w6_good in geos6 and w6_bad in geos6

    def min_w0_lift_cost(m_sz, w_ch):
        c_h = m_sz // 2
        best = 10**9
        for q in (-2, -1, 0, 1, 2):
            e0, e1 = c_h + m_sz * q, c_h - m_sz * q
            for te in (0, 1):
                tot = len(w_ch) + single_packet_dp(m_sz, w_ch, 0, e0)[0] + single_packet_dp(m_sz, w_ch, 0, e1)[0] \
                    + 3 * abs(chi_chamber(m_sz, (e0, e1), te) - chi_chamber(m_sz, (0, 0), 0))
                best = min(best, tot)
        return best

    assert min_w0_lift_cost(6, w6_good) == 10 <= b_cap(12) == 13
    assert min_w0_lift_cost(6, w6_bad) == 14 > b_cap(12) == 13

    sig8 = paired_half_turn(8)
    w8_good = (-8, -8, -2, 6, -4, -4)
    w8_bad = (8, 8, 6, -2, 4, 4)
    assert apply_word(sig8, w8_good) == list(range(8)) and apply_word(sig8, w8_bad) == list(range(8))
    assert min_w0_lift_cost(8, w8_good) == 14 <= b_cap(14) == 17
    assert min_w0_lift_cost(8, w8_bad) == 18 > b_cap(14) == 17

    # 5C. Obstruction 2: Zero-Winding w = q0 + q1 = 0 Failure on N=12 R_5 and N=14 R_7:
    for n_sz, u_rot, exp_w0, exp_any in ((12, 5, 15, 13), (14, 7, 19, 17)):
        m_sz = n_sz - 6
        p_rot = [(i + u_rot) % n_sz for i in range(n_sz)]
        s_pos = (-u_rot) % n_sz
        # Start cuts for Packet 0 at s_pos..s_pos+2, Packet 1 at s_pos+3..s_pos+5:
        a0_s = s_pos if s_pos <= m_sz else s_pos - n_sz
        a1_s = a0_s
        ts_s = 0
        assert [x % n_sz for x in packet_starts_2(m_sz, (a0_s, a1_s), ts_s)] == [s_pos, (s_pos + 3) % n_sz]
        best_w0, best_any, best_word = 10**9, 10**9, None
        for q0 in range(-2, 3):
            for q1 in range(-2, 3):
                w_s = q0 + q1
                e0_t, e1_t = m_sz * q0 + 3 * w_s, m_sz * q1 + 3 * w_s
                src_l = [p_rot[f_embed(m_sz, (a0_s, a1_s), i) % n_sz] for i in range(m_sz)]
                dst_l = [f_embed(m_sz, (e0_t, e1_t), i) % n_sz for i in range(m_sz)]
                pos_d = {lab: idx for idx, lab in enumerate(dst_l)}
                sig_c = [pos_d[lab] for lab in src_l]
                d_c, all_geos = bfs_all_geodesics(m_sz, sig_c)
                for gw in all_geos:
                    c0_v = single_packet_dp(m_sz, gw, a0_s, e0_t)[0]
                    c1_v = single_packet_dp(m_sz, gw, a1_s, e1_t)[0]
                    xm_v = abs(chi_chamber(m_sz, (e0_t, e1_t), 0) - chi_chamber(m_sz, (a0_s, a1_s), ts_s))
                    tot_v = d_c + c0_v + c1_v + 3 * xm_v
                    if w_s == 0:
                        best_w0 = min(best_w0, tot_v)
                    if tot_v < best_any:
                        best_any = tot_v
                        best_word = compile_two_packet_word(m_sz, gw, a0_s, a1_s, ts_s, e0_t, e1_t, 0)
        assert best_w0 == exp_w0 and best_any == exp_any == b_cap(n_sz)
        assert len(best_word) == exp_any and apply_word(p_rot, best_word) == list(range(n_sz))

    # 5D. Obstruction 3: Passive Riding (1055) Gap-Merge Irreversibility & Claude's 12-Site Board:
    # Under passive riding f_{j,eps}(g) = g - eps * chi_{I_j}(g mod 6), W = [1, -1] sends both g=0 and g=1 to 1:
    def f_passive(m_sz, mv, g):
        j = abs(mv) - 1
        eps = 1 if mv > 0 else -1
        return g - eps if 1 <= (g - j) % m_sz <= 3 else g

    assert f_passive(6, -1, f_passive(6, 1, 0)) == f_passive(6, -1, f_passive(6, 1, 1)) == 0
    w_sep = compile_two_packet_word(6, [1, -1], 0, 1, 0, 0, 2, 0)
    assert len(w_sep) == 5
    claude_board = [6, 7, 11, 10, 9, 8, 0, 1, 2, 3, 4, 5]
    # Contiguous {0..5} two-packet lift costs 14 > B_12 = 13 (since child [3,4,2,1,0,5] has d_4 = 5 > B_6 = 4),
    # whereas scattered triple {6,7,8} at {0,1,5} (g_2=3 -> 1-turn gather [-3]!) + {0,1,2} at {6,7,8} sorts in 12 <= 13:
    after_gather_678 = apply_turn(claude_board, -3)
    assert after_gather_678[:3] == [6, 7, 8] and after_gather_678[6:9] == [0, 1, 2]
    # Lift child [11,10,9, 3,4,5] -> [9,10,11, 3,4,5] on m=6 (which is a single swap on m=6: d_4([2,1,0,3,4,5]) = 3? Check exact):
    # Optimal 12-turn physical word on claude_board:
    claude_word = [2, 1, -8, 11, -12, 10, 9, -11, 6, 5, 4, -1]
    assert len(claude_word) == 12 <= b_cap(12) == 13
    assert apply_word(claude_board, claude_word) == list(range(12))

    # 5E. Obstruction 4: Balanced Extremal Deletion (1052) at N=21 & Unbalanced 6-Odd Deletion at N=14:
    p21 = [4, 3] + list(range(5, 21)) + [0, 1, 2]
    # Alternative 6-largest-label deletion {15..20}: lifts 15-site word (13 moves) by +6 moves = 19 moves:
    w15 = list(range(12, 3, -1)) + [-1, -3, -3, 2]
    assert len(w15) == 13 and apply_word([4, 3] + list(range(5, 15)) + [0, 1, 2], w15) == list(range(15))
    w21_lifted = compile_two_packet_word(15, w15, 12, 12, 0, 15, 15, 0)
    assert len(w21_lifted) == 19 and apply_word(p21, w21_lifted) == list(range(21))

    print(
        f"[PASS] Check 5 (Paired Half-Turn 18..50 & 4 Obstructions): "
        f"pht pass={len(pass_sizes)}/17, geodesics (10 vs 14, 14 vs 18), "
        f"w!=0 (13 vs 15, 17 vs 19), Claude12=12, R3(0 1)=19"
    )


def affine_inversions(lift):
    """Exact circular adjacent length ell(w) of a periodic lift w (given by w[0..n-1])."""
    n = len(lift)
    total = 0
    for i in range(n):
        wi = lift[i]
        for j in range(i + 1, i + n):
            per, r = divmod(j, n)
            wj = lift[r] + per * n
            if wi > wj:
                total += (wi - wj + n - 1) // n
    return total


def minimum_periodic_lift(perm):
    n = len(perm)
    disp = [(perm[i] - i) % n for i in range(n)]
    k_low = sum(disp) // n
    for i in sorted(range(n), key=disp.__getitem__, reverse=True)[:k_low]:
        disp[i] -= n
    return [i + disp[i] for i in range(n)]


def erase_one_extremal(lift, s_idx):
    """Manuscript (1050) single-wire erasure at index s_idx."""
    n = len(lift)
    m = n - 1
    ws = lift[s_idx]

    def w_at(k):
        per, r = divmod(k, n)
        return lift[r] + per * n

    return [w_at(s_idx + 1 + j) - s_idx - 1 - ((w_at(s_idx + 1 + j) - ws) // n) for j in range(m)]


def verify_common_diagonal_zero_slack():
    # 6A. Jerrum Re-Pairing Invariance on Common-Diagonal Full-Width Lifts (1051):
    rng = random.Random(20261201)
    jerrum_checks = 0
    for _ in range(120):
        n = rng.randint(14, 24)
        b = rng.randint(4, n - 4)
        a = n - b
        # Construct P with >= 6 fixed points on diagonal D_b (P[z] = (z + b) % n)
        # and remaining sites strictly interior (displacements in (-a, b)) so width == n:
        diag_sites = sorted(rng.sample(range(n), 6))
        rem_src = [i for i in range(n) if i not in diag_sites]
        # Start from pure rotation R_b, then apply random adjacent swaps among `rem_src` that keep residues in 1..b-1:
        # In R_b, every site has residue b; swapping rem_src[k] and rem_src[k+1]?
        # Better: build a balanced periodic lift directly!
        # Assign 3 of diag_sites to -a, 3 of diag_sites to +b (sum = 3*(b - a)).
        # On the remaining m = n - 6 sites, start from R_b's lift (say m_low = a - 3 sites at -a and b - 3 sites at +b)
        # and apply random swaps of targets between (-a) and (+b) wires so their displacements stay strictly in [-a, b]!
        low_rem = rng.sample(rem_src, b - 3)
        low_set = set(diag_sites[:3]) | set(low_rem)
        lift = [i - a if i in low_set else i + b for i in range(n)]
        # Perturb non-diagonal wires while keeping displacements in [-a, b]:
        for _ in range(n * 2):
            u, v = rng.sample(rem_src, 2)
            # Try swapping lift[u] and lift[v] (in the period where |new_disp| stays in [-a, b]):
            du_new = lift[v] - u
            dv_new = lift[u] - v
            if -a <= du_new <= b and -a <= dv_new <= b:
                lift[u], lift[v] = lift[v], lift[u]
        p_board = [lift[i] % n for i in range(n)]
        d2_base = affine_inversions(minimum_periodic_lift(p_board))
        assert affine_inversions(lift) == d2_base

        # Test all C(6, 3) = 20 re-partitionings Z_6 = S_0 (lower -a) u S_1 (upper +b):
        for s0 in combinations(diag_sites, 3):
            s0_set = set(s0)
            lift_re = list(lift)
            for z in diag_sites:
                lift_re[z] = z - a if z in s0_set else z + b
            assert sum(lift_re[i] - i for i in range(n)) == 0
            assert max(lift_re[i] - i for i in range(n)) - min(lift_re[i] - i for i in range(n)) == n
            assert affine_inversions(lift_re) == d2_base
            # Perform 3 (min, max) pair erasures using S_0 and S_1:
            cur_l = list(lift_re)
            # Track actual deleted labels or verify child d2 directly by simultaneous compression:
            s1 = [z for z in diag_sites if z not in s0_set]
            # Sequential min-then-max erasure on S_0 and S_1:
            for k_pair in range(3):
                cur_n = len(cur_l)
                min_d = min(cur_l[i] - i for i in range(cur_n))
                idx_min = next(i for i in range(cur_n) if cur_l[i] - i == min_d)
                cur_l = erase_one_extremal(cur_l, idx_min)
                cur_n = len(cur_l)
                max_d = max(cur_l[i] - i for i in range(cur_n))
                idx_max = next(i for i in range(cur_n) if cur_l[i] - i == max_d)
                cur_l = erase_one_extremal(cur_l, idx_max)
            d2_child = affine_inversions(cur_l)
            assert d2_base - d2_child == 3 * (n - 3)
            assert len(s1) == 3
            jerrum_checks += 1

    # 6B. Exhaustive 6-Gap Cyclic Re-Partitioning Minimax <= floor(m / 2) for 4 <= m <= 24:
    comp_checked = 0
    for m in range(4, 25):
        worst = 0
        for g0 in range(m + 1):
            for g1 in range(m + 1 - g0):
                for g2 in range(m + 1 - g0 - g1):
                    for g3 in range(m + 1 - g0 - g1 - g2):
                        for g4 in range(m + 1 - g0 - g1 - g2 - g3):
                            g5 = m - g0 - g1 - g2 - g3 - g4
                            g = (g0, g1, g2, g3, g4, g5)
                            val = min(max(g[i] + g[(i + 1) % 6], g[(i + 3) % 6] + g[(i + 4) % 6]) for i in range(3))
                            if val > worst:
                                worst = val
                            comp_checked += 1
        assert worst == m // 2

    # 6C. Exact Variable-Offset Leading-Edge Gather + Trailing-Edge Disperse Residue Table:
    width = 8
    moves8 = [s for i in range(1, width - 2) for s in (i, -i)]

    def bfs_offset_table(p0_idx, r1, r2):
        init = ['L'] * width
        init[p0_idx], init[p0_idx + 1 + r1], init[p0_idx + 2 + r1 + r2] = 0, 1, 2
        root = tuple(range(width))
        dist = {root: ()}
        q = deque([root])
        res = {}
        while q:
            u = q.popleft()
            w = dist[u]
            st = [init[k] for k in u]
            mp = [i for i, x in enumerate(st) if x != 'L']
            if mp[2] - mp[0] == 2:
                key = (mp[0], (st[mp[0]], st[mp[1]], st[mp[2]]))
                if key not in res:
                    res[key] = w
            if len(w) >= 4:
                continue
            for mv in moves8:
                s = abs(mv) - 1
                lst = list(u)
                if mv > 0:
                    lst[s:s + 4] = [lst[s + 1], lst[s + 2], lst[s + 3], lst[s]]
                else:
                    lst[s:s + 4] = [lst[s + 3], lst[s], lst[s + 1], lst[s + 2]]
                v = tuple(lst)
                if v not in dist:
                    dist[v] = w + (mv,)
                    q.append(v)
        return res

    expected_eps = {
        (0, 0): 0, (0, 1): 1, (0, 2): 1,
        (1, 0): 1, (1, 1): 2, (1, 2): 1,
        (2, 0): 1, (2, 1): 1, (2, 2): 2,
    }
    for r1 in range(3):
        for r2 in range(3):
            src_t = bfs_offset_table(1, r1, r2)
            dst_t = bfs_offset_table(4 - r1 - r2, r1, r2)
            best_net = min(
                len(ws) + len( dst_t[(cs_t, pi_s)] ) + (cs_s - 1) + (4 - cs_t) - (r1 + r2)
                for (cs_s, pi_s), ws in src_t.items()
                for (cs_t, pi_t) in dst_t
                if pi_t == pi_s
            )
            assert best_net == expected_eps[(r1, r2)]

    # Literal full-circle exact m + 3 overhead replay when 3 | g_1, g_2, g_3, g_4 on scattered diagonal marks:
    for k_scale in (1, 2, 3):
        # Take N = 18 + 12 * k_scale, centered rotation R_{N//2} (so child is centered rotation on m = N - 6),
        # with scattered L having gaps g1 = 3*k_scale, g2 = 3 (span <= N//2 - 3) and U+ having g3 = 3, g4 = 3*k_scale!
        n = 18 + 12 * k_scale
        m = n - 6
        a = b = n // 2
        g1, g2 = 3 * k_scale, 3
        g3, g4 = 3, 3 * k_scale
        assert g1 + g2 <= a - 3 and g3 + g4 <= b - 3
        # Place L = (0, 1 + g1, 2 + g1 + g2) and U+ = (a, a + 1 + g3, a + 2 + g3 + g4) on R_b:
        p_rot = [(i + b) % n for i in range(n)]
        l_src = (0, 1 + g1, 2 + g1 + g2)
        u_src = (a, a + 1 + g3, a + 2 + g3 + g4)
        # Leading-edge leftward gather for L onto [0, 1, 2]:
        u_word = []
        # Jump x1 left by g1 (in steps of 3):
        pos1 = l_src[1]
        while pos1 > 1:
            u_word.append(-((pos1 - 3) % n + 1))
            pos1 -= 3
        # Jump x2 left by g1 + g2 (in steps of 3):
        pos2 = l_src[2]
        while pos2 > 2:
            u_word.append(-((pos2 - 3) % n + 1))
            pos2 -= 3
        # Leading-edge rightward gather for U+ onto [u_src[2]-2, u_src[2]-1, u_src[2]]:
        pos_u1 = u_src[1]
        while pos_u1 < u_src[2] - 1:
            u_word.append(pos_u1 % n + 1)
            pos_u1 += 3
        pos_u0 = u_src[0]
        while pos_u0 < u_src[2] - 2:
            u_word.append(pos_u0 % n + 1)
            pos_u0 += 3
        assert len(u_word) == (2 * g1 + g2) // 3 + (g3 + 2 * g4) // 3

        # Symmetric target gather V on id_n:
        # Target L* = ((x - a) % n for x in l_src) gathered RIGHT onto [x2 - a - 2 .. x2 - a];
        # Target U* = ((y + b) % n for y in u_src) gathered LEFT onto [y0 + b .. y0 + b + 2]!
        l_dst = tuple((x - a) % n for x in l_src)
        u_dst = tuple((y + b) % n for y in u_src)
        v_word = []
        # Gather L* rightward onto [l_dst[2]-2 .. l_dst[2]]:
        p_ld1 = l_dst[1]
        while (l_dst[2] - p_ld1 - 1) % n > 0:
            v_word.append(p_ld1 % n + 1)
            p_ld1 = (p_ld1 + 3) % n
        p_ld0 = l_dst[0]
        while (l_dst[2] - p_ld0 - 2) % n > 0:
            v_word.append(p_ld0 % n + 1)
            p_ld0 = (p_ld0 + 3) % n
        # Gather U* leftward onto [u_dst[0] .. u_dst[0]+2]:
        p_ud1 = u_dst[1]
        while (p_ud1 - u_dst[0] - 1) % n > 0:
            v_word.append(-((p_ud1 - 3) % n + 1))
            p_ud1 = (p_ud1 - 3) % n
        p_ud2 = u_dst[2]
        while (p_ud2 - u_dst[0] - 2) % n > 0:
            v_word.append(-((p_ud2 - 3) % n + 1))
            p_ud2 = (p_ud2 - 3) % n
        assert len(v_word) == (g1 + 2 * g2) // 3 + (2 * g3 + g4) // 3

        b_after_u = apply_word(p_rot, u_word)
        id_after_v = apply_word(list(range(n)), v_word)
        p0_s, p1_s = 0, (u_src[2] - 2) % n
        p0_d, p1_d = (l_dst[2] - 2) % n, u_dst[0] % n
        assert [b_after_u[(p0_s + j) % n] for j in range(3)] == [id_after_v[(p0_d + j) % n] for j in range(3)]
        assert [b_after_u[(p1_s + j) % n] for j in range(3)] == [id_after_v[(p1_d + j) % n] for j in range(3)]

        # Lift Pkt0 left by (a - g1 - g2) and Pkt1 right by (b - g3 - g4) (1 crossing -> -3):
        # Canonical start cuts: p0_s = 0, p1_s > 0 => c1_s = p1_s, c0_s = n - 3 - ... use lift formula!
        s1_lift = p1_s - n  # so 3 <= p0_s - s1_lift <= n - 3 => chi_s = 0!
        a0_c, a1_c = p0_s - 3, s1_lift
        # Unwrapped target packet starts: p0_e = p0_s - (a - g1 - g2), p1_e = s1_lift + (b - g3 - g4)!
        p0_e = p0_s - (a - g1 - g2)
        p1_e = s1_lift + (b - g3 - g4)
        assert p0_e % n == p0_d and p1_e % n == p1_d
        ch_e = (p0_e - p1_e) // n
        assert ch_e == -1  # Exact single crossing!
        e0_c = p0_e - 3 - 3 * ch_e
        e1_c = p1_e + 3 * ch_e
        pure_mid_cost = abs(e0_c - a0_c) + abs(e1_c - a1_c) + 3 * abs(ch_e - 0)
        assert len(u_word) + pure_mid_cost + len(v_word) == n - 3 == m + 3

        # Verify child is pure half-turn R_{m//2} on m sites and full word sorts p_rot in d_4(R_{m//2}) + m + 3!
        src_l = [b_after_u[f_embed(m, (a0_c, a1_c), i) % n] for i in range(m)]
        dst_l = [id_after_v[f_embed(m, (e0_c, e1_c), i) % n] for i in range(m)]
        pos_d = {lab: idx for idx, lab in enumerate(dst_l)}
        sig_m = [pos_d[lab] for lab in src_l]
        assert sig_m == [(i + m // 2) % m for i in range(m)]
        # Build guarded linear rectangle word for R_{m//2} (0 cut overrun at cuts outside 0):
        ch_w = sort_any_child_perm(m, sig_m)
        mid_w = compile_two_packet_word(m, ch_w, a0_c, a1_c, 0, e0_c, e1_c, 0)
        full_w = u_word + mid_w + invert_word(v_word)
        assert apply_word(p_rot, full_w) == list(range(n))

    # 6D. Symbolic Equidistant Obstruction Family P_k on N = 6k (k = 3, 4, 5, 6):
    for k in (3, 4, 5, 6):
        n = 6 * k
        # R_{3k} with all pairs (2j, 2j+1) swapped EXCEPT (0,1), (2k,2k+1), (4k,4k+1):
        pk = [(i + 3 * k) % n for i in range(n)]
        unswapped = {0, 2 * k, 4 * k}
        for j2 in range(0, n, 2):
            if j2 not in unswapped:
                pk[j2], pk[j2 + 1] = pk[j2 + 1], pk[j2]
        w_min = minimum_periodic_lift(pk)
        # Verify unique 6 extremal wires are {0, 1, 2k, 2k+1, 4k, 4k+1}:
        ext_wires = [i for i in range(n) if abs(w_min[i] - i) == 3 * k]
        assert ext_wires == [0, 1, 2 * k, 2 * k + 1, 4 * k, 4 * k + 1]
        # Under fixed assignment L = (0, 2k, 4k) -> (-3k, -k, +k), min unwrapped travel through ANY contiguous [z, z+1, z+2]:
        s_l = (0, 2 * k, 4 * k)
        t_l = (-3 * k, -k, k)
        min_extra_l = min(
            sum(abs(s_l[r] - (z + pi[r])) + abs((z + pi[r]) - t_l[r]) for r in range(3)) - 9 * k
            for z in range(-4 * k, 5 * k)
            for pi in permutations(range(3))
        )
        assert min_extra_l == 2 * (k - 2)
        # Whereas cyclic re-partitioning S_0 = (0, 1, 2k) and S_1 = (2k+1, 4k, 4k+1) gives span 2k - 2 <= 3k!
        assert (2 * k - 0 - 2) <= 3 * k and ((4 * k + 1) - (2 * k + 1) - 2) <= 3 * k

    print(
        f"[PASS] Check 6 (Common-Diagonal Zero-Slack & Obstructions): "
        f"{jerrum_checks} Jerrum re-pairings, {comp_checked} 6-gap compositions (<=m//2), "
        f"residue excess<=2, P_k extra=2(k-2)"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-minimax-n", type=int, default=22,
                        help="largest circumference N for exhaustive pure-transport minimax check")
    args = parser.parse_args()

    s6_table = build_s6_linear_table()
    s6_hist = {}
    for w in s6_table.values():
        s6_hist[len(w)] = s6_hist.get(len(w), 0) + 1
    assert sorted(s6_hist.items()) == [(0, 1), (1, 6), (2, 27), (3, 111), (4, 281), (5, 243), (6, 51)]

    res_table = build_scattered_residue_gather_table()

    verify_winding_classification()
    verify_dynamic_cut_transport(s6_table)
    verify_scattered_gather_and_end_to_end(res_table)
    verify_pure_transport_minimax(args.max_minimax_n)
    verify_paired_half_turn_and_obstructions(s6_table)
    verify_common_diagonal_zero_slack()
    print("ALL SIX-SITE SCATTERED TRANSPORT VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
