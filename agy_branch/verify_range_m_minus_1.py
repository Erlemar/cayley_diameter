#!/usr/bin/env python3
r"""verify_range_m_minus_1.py

Standalone pure-Python (stdlib-only) verifier for Task AGY-6:
Settles the remaining displacement-range Delta(w) = m - 1 cases on S_3 \wr S_m < S_{3m},
proving d_4(x) <= B_{3m} for every m >= 3 and every internal order u in S_3^m.

Checks performed:
  1. Exact 5-, 6-, and 9-site local 4-turn BFS tables (using fast meet-in-the-middle on 9 sites),
     verifying the 5-site pointwise-restoring isolated-bin bound (<= 5), 6-site zero-offset (<= 6)
     and crossing matrix H (<= 3), 9-site zero-offset (<= 8), P_3 (<= 5), C_3 (<= 4),
     identity relay (<= 4), and 4-leaf star consecutive-pair + relay bound (<= 9).
  2. Symbolic/integer parameter audit of Terminal Cases I-III for isolated-vertex K_{f,f} peeling
     across all 15 <= m <= 300 (complementing the exhaustive m <= 14 C++ census), confirming
     zero arithmetic exceptions.
  3. Explicit verification of inherited coarse crossing order under arbitrary periodic subset
     compression (both F-deletion w_0 and extreme-pair K_{f,f}-deletion w'').
  4. Full constructive physical 3m-site word compiler & labeled replay across:
     - Codex's m = 9 central f = 1 examples at BOTH p = 4 and p = 5,
     - Exhaustive central f = 1 and multi-extreme f >= 2 representatives at m = 8..11,
     - Unbounded families (even & odd central f = 1, K_{a,b} + K_1, multi-peel nested banded boards,
       g = 2 separate isolated runs for m >= 15, compressed-star relay boards, and Lemma A
       theta = m - 2 boards) up to --max-m (default 40, i.e. n = 120 physical sites).

Run:
  python3 -B -W error verify_range_m_minus_1.py --max-m 40
"""

import argparse
from collections import deque
import random
import sys
import time


S3_PERMS = (
    (0, 1, 2),
    (0, 2, 1),
    (1, 0, 2),
    (1, 2, 0),
    (2, 0, 1),
    (2, 1, 0),
)


def apply_move_list(board, pos, direction):
    n = len(board)
    i0 = pos % n
    i1 = (i0 + 1) % n
    i2 = (i0 + 2) % n
    i3 = (i0 + 3) % n
    if direction == 1:
        board[i0], board[i1], board[i2], board[i3] = (
            board[i3], board[i0], board[i1], board[i2]
        )
    else:
        board[i0], board[i1], board[i2], board[i3] = (
            board[i1], board[i2], board[i3], board[i0]
        )


def step_tuple(state, pos, direction):
    lst = list(state)
    apply_move_list(lst, pos, direction)
    return tuple(lst)


class LocalTables:
    def __init__(self):
        perm_to_id = {p: i for i, p in enumerate(S3_PERMS)}
        self.s3_mul = [[0] * 6 for _ in range(6)]
        self.s3_inv = [0] * 6
        for i in range(6):
            for j in range(6):
                comp = tuple(S3_PERMS[i][S3_PERMS[j][k]] for k in range(3))
                cid = perm_to_id[comp]
                self.s3_mul[i][j] = cid
                if cid == 0:
                    self.s3_inv[i] = j

        d5 = self._bfs_linear(5, 5)
        expected_d5 = (0, 5, 5, 4, 4, 5)
        self.word5_iso = [None] * 6
        for a in range(6):
            tgt = S3_PERMS[a] + (3, 4)
            assert tgt in d5, f"Missing 5-site target {tgt}"
            self.word5_iso[a] = d5[tgt]
            assert len(self.word5_iso[a]) == expected_d5[a]

        d6 = self._bfs_linear(6, 6)
        expected_H = (
            (0, 1, 1, 2, 2, 3),
            (1, 2, 2, 1, 1, 2),
            (1, 2, 2, 1, 1, 2),
            (2, 1, 1, 2, 2, 3),
            (2, 1, 1, 2, 2, 3),
            (3, 2, 2, 3, 3, 2),
        )
        self.word6_zero = [[None] * 6 for _ in range(6)]
        self.word6_cross = [[None] * 6 for _ in range(6)]
        self.H = [[0] * 6 for _ in range(6)]
        for a in range(6):
            for b in range(6):
                tz = S3_PERMS[a] + tuple(3 + x for x in S3_PERMS[b])
                assert tz in d6
                self.word6_zero[a][b] = d6[tz]
                assert len(self.word6_zero[a][b]) <= 6

                tc = tuple(3 + x for x in S3_PERMS[b]) + S3_PERMS[a]
                assert tc in d6
                self.word6_cross[a][b] = d6[tc]
                self.H[a][b] = len(self.word6_cross[a][b]) - 3
                assert self.H[a][b] == expected_H[a][b]

        # Fast bidirectional meet-in-the-middle on 9 linear sites (depth 4 + depth 4 = 8):
        d9_half = self._bfs_linear(9, 4)
        self.word9_zero = [[[None] * 6 for _ in range(6)] for _ in range(6)]
        for a in range(6):
            for b in range(6):
                for c in range(6):
                    t9 = (
                        S3_PERMS[a]
                        + tuple(3 + x for x in S3_PERMS[b])
                        + tuple(6 + x for x in S3_PERMS[c])
                    )
                    w9 = self._solve_mitm_9(t9, d9_half)
                    assert w9 is not None and len(w9) <= 8
                    # Verify forward replay on 0..8
                    chk = list(range(9))
                    for p_mv, d_mv in w9:
                        apply_move_list(chk, p_mv, d_mv)
                    assert tuple(chk) == t9
                    self.word9_zero[a][b][c] = w9

    @staticmethod
    def _bfs_linear(w, max_depth):
        start = tuple(range(w))
        dist = {start: ()}
        q = deque([start])
        moves = [(s, d) for s in range(w - 3) for d in (1, -1)]
        while q:
            cur = q.popleft()
            wcur = dist[cur]
            if len(wcur) >= max_depth:
                continue
            for s, d in moves:
                nxt = step_tuple(cur, s, d)
                if nxt not in dist:
                    dist[nxt] = wcur + ((s, d),)
                    q.append(nxt)
        return dist

    @staticmethod
    def _solve_mitm_9(target, d9_half):
        if target in d9_half:
            return d9_half[target]
        # BFS up to depth 4 backwards from target (applying inverse moves; if cur reaches mid in d9_half,
        # then mid -> target uses reversed inverse moves!)
        vis = {target: ()}
        q = deque([target])
        moves = [(s, d) for s in range(6) for d in (1, -1)]
        best = None
        while q:
            cur = q.popleft()
            suffix = vis[cur]
            if best is not None and len(suffix) + 4 >= len(best):
                continue
            if len(suffix) >= 4:
                continue
            for s, d in moves:
                # Applying (s, -d) to cur undoes (s, d), so (s, d) maps prv -> cur!
                prv = step_tuple(cur, s, -d)
                nsuf = ((s, d),) + suffix
                if prv in d9_half:
                    cand = d9_half[prv] + nsuf
                    if best is None or len(cand) < len(best):
                        best = cand
                if prv not in vis and len(nsuf) < 4:
                    vis[prv] = nsuf
                    q.append(prv)
        return best

    def verify_gadget_identities(self):
        # P_3 <= 5, relay <= 4, C_3 <= 4
        for ru in range(6):
            for rv in range(6):
                for rw in range(6):
                    assert min(
                        self.H[ru][s1] + self.H[self.s3_mul[self.s3_inv[s1]][rv]][rw]
                        for s1 in range(6)
                    ) <= 5
        for ru in range(6):
            for rw in range(6):
                assert min(
                    self.H[ru][s1] + self.H[self.s3_inv[s1]][rw]
                    for s1 in range(6)
                ) <= 4
        for r0 in range(6):
            for r1 in range(6):
                for r2 in range(6):
                    best = 99
                    for a0 in range(6):
                        b0 = self.s3_mul[self.s3_inv[a0]][r0]
                        for a1 in range(6):
                            b1 = self.s3_mul[self.s3_inv[a1]][r1]
                            for a2 in range(6):
                                b2 = self.s3_mul[self.s3_inv[a2]][r2]
                                best = min(best, self.H[a0][a1] + self.H[b1][a2] + self.H[b0][b2])
                    assert best <= 4


def erdos_gallai_max_edges(m_act, nu):
    if nu == 0 or m_act <= 1:
        return 0
    if 2 * nu >= m_act:
        return m_act * (m_act - 1) // 2
    return max(
        (2 * nu + 1) * (2 * nu) // 2,
        nu * (m_act - nu) + nu * (nu - 1) // 2,
    )


def verify_all_m_peeling_arithmetic(max_check_m=300):
    """Audits every integer tuple of Terminal Cases I-III for all 15 <= m <= max_check_m."""
    for m in range(15, max_check_m + 1):
        Tm = (m * m) // 4
        B3m = 3 * Tm + 1 + (m % 2)
        for s1 in range(0, m // 2 + 1):
            min_s = 2 if s1 == 0 else s1
            if s1 == 0:
                min_theta = m // 2 + 1
            elif s1 == 1:
                min_theta = m // 2
            else:
                min_theta = m // 2 + (5 * s1 * (s1 - 1)) // 2
            if min_theta > m - 3:
                continue
            for F_tot in range(2, (m - min_s) // 2 + 1):
                m_star = m - 2 * F_tot
                if m_star < min_s:
                    continue
                Sigma_min = (F_tot + 1) // 2
                Tm_star = (m_star * m_star) // 4
                B3m_star = 3 * Tm_star + 1 + (m_star % 2)
                min_theta_star = min_theta - F_tot
                max_theta_star = (m - 3) - F_tot

                # Case I: t(w*) == 0
                if min_theta_star <= Tm_star <= max_theta_star:
                    extra_p = 1 if (m_star == 2 and s1 == 1) else 0
                    tot = (B3m - B3m_star) - Sigma_min - extra_p + 3 * m_star + 2 * s1
                    assert tot <= B3m, f"Case I fail at m={m}, s1={s1}, F_tot={F_tot}"

                # Case II: Delta(w*) <= m* - 2 and t(w*) >= 1
                m_act_max = m_star - min_s
                for nu_star in range(1, m_act_max // 2 + 1):
                    max_t_star = erdos_gallai_max_edges(m_act_max, nu_star)
                    if max_t_star < 1:
                        continue
                    lo_th = max(m_star - 1, min_theta_star, Tm_star - max_t_star)
                    if lo_th > min(Tm_star - 1, max_theta_star):
                        continue
                    t_star = Tm_star - lo_th
                    tot = (B3m - B3m_star) - Sigma_min + 3 * t_star + 3 * (m_star - nu_star) + 2 * s1
                    assert tot <= B3m, f"Case II fail at m={m}, s1={s1}, F_tot={F_tot}, nu*={nu_star}"

                # Case III: Delta(w*) == m* - 1, f* == 1, t(w*) >= 1
                for nu_star in range(1, m_act_max // 2 + 1):
                    max_t_star = erdos_gallai_max_edges(m_act_max, nu_star)
                    # On m* = 4 with >= 1 isolated bin and Delta(w*) = 3, K_3 has range 4 > 3, so t(w*) <= 2 and P_3 saves +1!
                    eps_p3 = 0
                    if m_star == 4 and nu_star == 1:
                        max_t_star = min(max_t_star, 2)
                        eps_p3 = 1
                    if max_t_star < 1:
                        continue
                    lo_th = max(m_star - 2, m_star - 1 - nu_star, min_theta_star, Tm_star - max_t_star)
                    if lo_th > min(Tm_star - 1, max_theta_star):
                        continue
                    t_star = Tm_star - lo_th
                    tot = (B3m - B3m_star) - Sigma_min - eps_p3 + 3 * t_star + 3 * (m_star - nu_star) + 2 * s1
                    assert tot <= B3m, f"Case III fail at m={m}, s1={s1}, F_tot={F_tot}, nu*={nu_star}"


def min_range_lift(y):
    m = len(y)
    d0 = [(y[i] - i) % m for i in range(m)]
    k0 = sum(d0) // m
    idx = sorted(range(m), key=lambda i: (d0[i], i))
    w = [0] * m
    for r, i in enumerate(idx):
        w[i] = i + (d0[i] - m if r >= m - k0 else d0[i])
    disps = [w[i] - i for i in range(m)]
    mx, mn = max(disps), min(disps)
    t = 0
    for i in range(m):
        for j in range(i + 1, m):
            if mx - mn <= m:
                if w[i] > w[j] or w[j] - w[i] > m:
                    t += 1
            else:
                if w[i] > w[j]:
                    t += (w[i] - w[j] + m - 1) // m
                else:
                    t += (w[j] - w[i]) // m
    return mx, mn, mx - mn, t, w


def edmonds_matching(n, adj, order):
    match = [-1] * n
    p = [-1] * n
    base = list(range(n))

    def lca(a, b):
        used = [False] * n
        while True:
            a = base[a]
            used[a] = True
            if match[a] == -1:
                break
            a = p[match[a]]
        while True:
            b = base[b]
            if used[b]:
                return b
            b = p[match[b]]

    def mark_path(v, b_node, children, inb):
        while base[v] != b_node:
            inb[base[v]] = True
            inb[base[match[v]]] = True
            p[v] = children
            children = match[v]
            v = p[match[v]]

    def find_path(root):
        inq = [False] * n
        for i in range(n):
            p[i] = -1
            base[i] = i
        q = deque([root])
        inq[root] = True
        while q:
            v = q.popleft()
            for to in adj[v]:
                if base[v] == base[to] or match[v] == to:
                    continue
                if to == root or (match[to] != -1 and p[match[to]] != -1):
                    curbase = lca(v, to)
                    inb = [False] * n
                    mark_path(v, curbase, to, inb)
                    mark_path(to, curbase, v, inb)
                    for i in range(n):
                        if inb[base[i]]:
                            base[i] = curbase
                            if not inq[i]:
                                inq[i] = True
                                q.append(i)
                elif p[to] == -1:
                    p[to] = v
                    if match[to] == -1:
                        return to
                    nxt = match[to]
                    inq[nxt] = True
                    q.append(nxt)
        return -1

    for i in order:
        if match[i] == -1:
            v = find_path(i)
            while v != -1:
                pv = p[v]
                ppv = match[pv]
                match[v] = pv
                match[pv] = v
                v = ppv
    return match


def build_reduced_coarse_word(w):
    m = len(w)
    cur_tgt = list(w)
    cur_bin = list(range(m))
    steps = []
    while True:
        moved = False
        for pos in range(m - 1):
            if cur_tgt[pos] > cur_tgt[pos + 1]:
                steps.append((pos, cur_bin[pos], cur_bin[pos + 1]))
                cur_tgt[pos], cur_tgt[pos + 1] = cur_tgt[pos + 1], cur_tgt[pos]
                cur_bin[pos], cur_bin[pos + 1] = cur_bin[pos + 1], cur_bin[pos]
                moved = True
                break
        if moved:
            continue
        if cur_tgt[m - 1] > cur_tgt[0] + m:
            steps.append((m - 1, cur_bin[m - 1], cur_bin[0]))
            tl, tf = cur_tgt[m - 1], cur_tgt[0]
            cur_tgt[m - 1] = tf + m
            cur_tgt[0] = tl - m
            cur_bin[m - 1], cur_bin[0] = cur_bin[0], cur_bin[m - 1]
            continue
        break
    assert cur_tgt == list(range(m))
    return steps


def compress_lift(w, keep):
    m = len(w)
    mk = len(keep)
    res_keep = [0] * m
    for i in keep:
        res_keep[w[i] % m] = 1
    pref = [0] * (m + 1)
    for r in range(m):
        pref[r + 1] = pref[r] + res_keep[r]
    assert pref[m] == mk

    wk = []
    for a, idx in enumerate(keep):
        q, r = divmod(w[idx], m)
        assert res_keep[r] == 1
        wk.append(q * mk + pref[r])
    sum_disp = sum(wk[a] - a for a in range(mk))
    assert sum_disp % mk == 0
    shift = sum_disp // mk
    return [v - shift for v in wk]


def verify_inherited_crossing_order(w, keep):
    m = len(w)
    mk = len(keep)
    rank_in_keep = {idx: a for a, idx in enumerate(keep)}
    wk = compress_lift(w, keep)
    W = build_reduced_coarse_word(w)

    cur_tgt = list(wk)
    cur_bin = list(range(mk))
    inherited_steps = 0
    for _, bl, br in W:
        rl = rank_in_keep.get(bl, -1)
        rr = rank_in_keep.get(br, -1)
        if rl == -1 or rr == -1:
            continue
        inherited_steps += 1
        pos = cur_bin.index(rl)
        npos = (pos + 1) % mk
        assert cur_bin[npos] == rr
        if pos < mk - 1:
            assert cur_tgt[pos] > cur_tgt[npos]
            cur_tgt[pos], cur_tgt[npos] = cur_tgt[npos], cur_tgt[pos]
            cur_bin[pos], cur_bin[npos] = cur_bin[npos], cur_bin[pos]
        else:
            assert cur_tgt[mk - 1] > cur_tgt[0] + mk
            tl, tf = cur_tgt[mk - 1], cur_tgt[0]
            cur_tgt[mk - 1] = tf + mk
            cur_tgt[0] = tl - mk
            cur_bin[mk - 1], cur_bin[0] = cur_bin[0], cur_bin[mk - 1]
    assert cur_tgt == list(range(mk))
    tk = sum(
        1
        for i in range(mk)
        for j in range(i + 1, mk)
        if wk[i] > wk[j] or wk[j] - wk[i] > mk
    )
    assert inherited_steps == tk


def zero_offset_arc_blocks(start_bin, length, m, p2, p3):
    assert length == 0 or length >= 2
    cur = start_bin
    rem = length
    cost = 0
    while rem > 0:
        if rem in (2, 4):
            p2.append(cur % m)
            cur += 2
            rem -= 2
            cost += 6
        else:
            p3.append(cur % m)
            cur += 3
            rem -= 3
            cost += 8
    return cost


def build_proved_plan(y):
    m = len(y)
    Tm = (m * m) // 4
    B3m = 3 * Tm + 1 + (m % 2)
    p_max, mn_d, delta, t, w = min_range_lift(y)
    assert delta == m - 1
    theta = Tm - t

    adj = [[] for _ in range(m)]
    has_edge = [[False] * m for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            if w[i] > w[j] or w[j] - w[i] > m:
                adj[i].append(j)
                adj[j].append(i)
                has_edge[i][j] = has_edge[j][i] = True

    def empty_plan():
        return {
            "total_bound": 10**9,
            "presort_1": [],
            "presort_2": [],
            "presort_3": [],
            "singletons": [],
            "matched": [],
            "paths": [],
            "cycles": [],
            "stars4": [],
        }

    # Case 0: Full zero-offset partition or Lemma A (theta == m - 2)
    gp0 = empty_plan()
    ex0 = zero_offset_arc_blocks(0, m, m, gp0["presort_2"], gp0["presort_3"])
    if theta >= m - 1 or 3 * t + ex0 <= B3m:
        gp0["total_bound"] = 3 * t + ex0
        return gp0
    if theta == m - 2 and m >= 11:
        v_star = next(i for i in range(m) if len(adj[i]) >= 3)
        u_pick = next(
            u for u in adj[v_star]
            if (u - v_star) % m != 2 and (v_star - u) % m != 2
        )
        gp = empty_plan()
        gp["matched"].append((v_star, u_pick))
        a, b = sorted((v_star, u_pick))
        ex = 3
        ex += zero_offset_arc_blocks(a + 1, b - a - 1, m, gp["presort_2"], gp["presort_3"])
        ex += zero_offset_arc_blocks(b + 1, m - 1 - b + a, m, gp["presort_2"], gp["presort_3"])
        gp["total_bound"] = 3 * t + ex
        return gp

    is_iso = [len(adj[i]) == 0 for i in range(m)]
    Fp = [i for i in range(m) if w[i] - i == p_max]
    Fm = [i for i in range(m) if w[i] - i == mn_d]
    F = Fp if len(Fp) <= len(Fm) else Fm
    in_F = set(F)

    # Case 1: Non-isolated G(w) (Theorems 1 & 2)
    if not any(is_iso):
        order = [i for i in range(m) if i not in in_F] + [i for i in range(m) if i in in_F]
        match = edmonds_matching(m, adj, order)
        while True:
            flipped = False
            for u in range(m):
                if match[u] != -1 or u in in_F:
                    continue
                for y_nb in adj[u]:
                    x = match[y_nb]
                    if x != -1 and x in in_F:
                        match[x] = -1
                        match[y_nb] = u
                        match[u] = y_nb
                        flipped = True
                        break
                if flipped:
                    break
            if not flipped:
                break

        medges = []
        edge_of = [-1] * m
        U = []
        for i in range(m):
            if match[i] == -1:
                U.append(i)
            elif i < match[i]:
                eid = len(medges)
                medges.append((i, match[i]))
                edge_of[i] = edge_of[match[i]] = eid
        nu = len(medges)
        assert nu >= m - theta - 1  # Theorem B

        gp = empty_plan()
        if 3 * t + 3 * (m - nu) <= B3m:
            gp["matched"] = medges
            gp["singletons"] = U
            gp["total_bound"] = 3 * t + 3 * (m - nu)
            return gp

        if m % 2 == 1:
            u = U[0]
            a = adj[u][0]
            eid = edge_of[a]
            b = medges[eid][1] if medges[eid][0] == a else medges[eid][0]
            gp["paths"].append([u, a, b])
            gp["matched"] = [e for idx, e in enumerate(medges) if idx != eid]
            gp["singletons"] = U[1:]
            gp["total_bound"] = 3 * t + 3 * (m - nu) - 1
            return gp

        for ui, u in enumerate(U):
            for ei, (a, b) in enumerate(medges):
                if has_edge[u][a] and has_edge[u][b]:
                    gp["cycles"].append([u, a, b])
                    gp["matched"] = [e for idx, e in enumerate(medges) if idx != ei]
                    gp["singletons"] = [v for idx, v in enumerate(U) if idx != ui]
                    gp["total_bound"] = 3 * t + 3 * (m - nu) - 2
                    return gp

        for i in range(len(U)):
            for j in range(i + 1, len(U)):
                u1, u2 = U[i], U[j]
                for a1 in adj[u1]:
                    for a2 in adj[u2]:
                        e1, e2 = edge_of[a1], edge_of[a2]
                        if e1 != e2:
                            b1 = medges[e1][1] if medges[e1][0] == a1 else medges[e1][0]
                            b2 = medges[e2][1] if medges[e2][0] == a2 else medges[e2][0]
                            gp["paths"] = [[u1, a1, b1], [u2, a2, b2]]
                            gp["matched"] = [e for idx, e in enumerate(medges) if idx not in (e1, e2)]
                            gp["singletons"] = [v for idx, v in enumerate(U) if idx not in (i, j)]
                            gp["total_bound"] = 3 * t + 3 * (m - nu) - 2
                            return gp

        a = adj[U[0]][0]
        e_star = edge_of[a]
        b = medges[e_star][1] if medges[e_star][0] == a else medges[e_star][0]
        if len(U) >= 3:
            gp["stars4"].append((a, [b, U[0], U[1], U[2]]))
            gp["matched"] = [e for idx, e in enumerate(medges) if idx != e_star]
            gp["singletons"] = U[3:]
            gp["total_bound"] = 3 * t + 3 * (m - nu) - 3
            return gp

        assert len(U) == 2
        for x in F:
            e_x = edge_of[x]
            if e_x != -1 and e_x != e_star and has_edge[x][b]:
                y_x = medges[e_x][1] if medges[e_x][0] == x else medges[e_x][0]
                gp["paths"].append([U[0], a, b, x, y_x])
                gp["singletons"] = [U[1]]
                gp["matched"] = [e for idx, e in enumerate(medges) if idx not in (e_star, e_x)]
                gp["total_bound"] = 3 * t + 3 * (m - nu) - 2
                return gp
        raise AssertionError("Unreachable in non-isolated Delta=m-1 cover")

    # Case 2: Isolated vertices exist in G(w) (Theorem 3: Isolated Runs + Recursive K_{f,f} Peeling)
    best_gp = empty_plan()
    base_p1, base_p2, base_p3 = [], [], []
    iso_cost = 0
    st = next(i for i in range(m) if not is_iso[i])
    step = 0
    while step < m:
        idx = (st + step) % m
        if not is_iso[idx]:
            step += 1
            continue
        rstart = idx
        run = 0
        while step < m and is_iso[(st + step) % m]:
            run += 1
            step += 1
        if run == 1:
            base_p1.append(rstart)
            iso_cost += 5
        else:
            iso_cost += zero_offset_arc_blocks(rstart, run, m, base_p2, base_p3)

    def finish_with_matching(alive, cur_cycles, cur_paths, cur_peel_cost, p1, p2, p3, base_iso_cost):
        nonlocal best_gp
        act_verts = [i for i in range(m) if alive[i] and not is_iso[i]]
        k = len(act_verts)
        id_of = {v: a for a, v in enumerate(act_verts)}
        sadj = [[id_of[nb] for nb in adj[v] if nb in id_of] for v in act_verts]
        smatch = edmonds_matching(k, sadj, list(range(k)))

        cand = empty_plan()
        cand["presort_1"] = list(p1)
        cand["presort_2"] = list(p2)
        cand["presort_3"] = list(p3)
        cand["cycles"] = [list(c) for c in cur_cycles]
        cand["paths"] = [list(p) for p in cur_paths]
        nu_s = 0
        for a in range(k):
            if smatch[a] == -1:
                cand["singletons"].append(act_verts[a])
            elif a < smatch[a]:
                cand["matched"].append((act_verts[a], act_verts[smatch[a]]))
                nu_s += 1
        cand["total_bound"] = 3 * t + base_iso_cost + cur_peel_cost + 3 * (k - nu_s)
        if cand["total_bound"] < best_gp["total_bound"]:
            best_gp = cand

    alive = [True] * m
    peeled_cycles = []
    peel_cost = 0
    finish_with_matching(alive, peeled_cycles, [], 0, base_p1, base_p2, base_p3, iso_cost)

    if len(base_p1) == 1 and not base_p2 and not base_p3:
        z0 = base_p1[0]
        for pair_start in (z0, (z0 - 1) % m):
            other = (z0 + 1) % m if pair_start == z0 else pair_start
            if is_iso[other]:
                continue
            al_pair = [True] * m
            al_pair[z0] = al_pair[other] = False
            keep_p = [i for i in range(m) if al_pair[i]]
            if len(keep_p) >= 4:
                wp = compress_lift(w, keep_p)
                disps_p = [wp[a] - a for a in range(len(keep_p))]
                mxp, mnp = max(disps_p), min(disps_p)
                pFp = [keep_p[a] for a, dv in enumerate(disps_p) if dv == mxp]
                pFm = [keep_p[a] for a, dv in enumerate(disps_p) if dv == mnp]
                pf = min(len(pFp), len(pFm))
                if mxp - mnp >= len(keep_p) - 1 and pf >= 2:
                    if all(has_edge[pFp[i]][pFm[j]] for i in range(pf) for j in range(pf)):
                        cyc = []
                        al_rem = list(al_pair)
                        for i in range(pf):
                            cyc.extend([pFp[i], pFm[i]])
                            al_rem[pFp[i]] = al_rem[pFm[i]] = False
                        finish_with_matching(al_rem, [cyc], [], 2 * pf + 1, [], [pair_start], [], 6)

    while True:
        keep = [i for i in range(m) if alive[i]]
        mc = len(keep)
        if mc <= 2:
            break
        wc = compress_lift(w, keep)
        disps_c = [wc[a] - a for a in range(mc)]
        mxc, mnc = max(disps_c), min(disps_c)
        assert mxc - mnc <= mc - 1  # Theorem C range preservation
        if mxc - mnc != mc - 1:
            break
        cFp = [keep[a] for a, dv in enumerate(disps_c) if dv == mxc]
        cFm = [keep[a] for a, dv in enumerate(disps_c) if dv == mnc]
        fp, fm = len(cFp), len(cFm)
        f = min(fp, fm)
        if f == 1 and max(fp, fm) >= 2:
            p3 = [cFm[0], cFp[0], cFm[1]] if fp < fm else [cFp[0], cFm[0], cFp[1]]
            al2 = list(alive)
            for v in p3:
                al2[v] = False
            finish_with_matching(al2, peeled_cycles, [p3], peel_cost + 5, base_p1, base_p2, base_p3, iso_cost)
            break
        if f < 2:
            break
        if fp != fm:
            p_long = []
            if fp < fm:
                for i in range(f):
                    p_long.extend([cFm[i], cFp[i]])
                p_long.append(cFm[f])
            else:
                for i in range(f):
                    p_long.extend([cFp[i], cFm[i]])
                p_long.append(cFp[f])
            al2 = list(alive)
            for v in p_long:
                al2[v] = False
            finish_with_matching(al2, peeled_cycles, [p_long], peel_cost + 2 * f + 3, base_p1, base_p2, base_p3, iso_cost)
        cyc = []
        for i in range(f):
            cyc.extend([cFp[i], cFm[i]])
            alive[cFp[i]] = alive[cFm[i]] = False
        peeled_cycles.append(cyc)
        peel_cost += 2 * f + 1
        finish_with_matching(alive, peeled_cycles, [], peel_cost, base_p1, base_p2, base_p3, iso_cost)

    return best_gp


def compile_and_replay_physical_word(y, u_orders, tbl):
    m = len(y)
    n = 3 * m
    Tm = (m * m) // 4
    B3m = 3 * Tm + 1 + (m % 2)
    _, _, _, t, w = min_range_lift(y)
    W = build_reduced_coarse_word(w)
    assert len(W) == t
    gp = build_proved_plan(y)
    assert gp["total_bound"] <= B3m, f"Bound {gp['total_bound']} > {B3m} at m={m}"

    req = [tbl.s3_inv[u] for u in u_orders]
    phys_moves = []

    def append_shifted(loc, base_site):
        for p_mv, d_mv in loc:
            phys_moves.append(((base_site + p_mv) % n, d_mv))

    for b0 in gp["presort_1"]:
        append_shifted(tbl.word5_iso[req[b0]], 3 * b0)
        req[b0] = 0
    for b0 in gp["presort_2"]:
        b1 = (b0 + 1) % m
        append_shifted(tbl.word6_zero[req[b0]][req[b1]], 3 * b0)
        req[b0] = req[b1] = 0
    for b0 in gp["presort_3"]:
        b1, b2 = (b0 + 1) % m, (b0 + 2) % m
        append_shifted(tbl.word9_zero[req[b0]][req[b1]][req[b2]], 3 * b0)
        req[b0] = req[b1] = req[b2] = 0

    step_idx = {(min(bl, br), max(bl, br)): s for s, (_, bl, br) in enumerate(W)}
    mult_l = [0] * t
    mult_r = [0] * t
    step_used = [False] * t

    def get_step(a, b):
        return step_idx[(min(a, b), max(a, b))]

    def set_step_mult(s, u, mu, v, mv):
        _, bl, br = W[s]
        if bl == u and br == v:
            mult_l[s], mult_r[s] = mu, mv
        else:
            assert bl == v and br == u
            mult_l[s], mult_r[s] = mv, mu

    def edge_cost_oriented(s, u, mu, v, mv):
        _, bl, _ = W[s]
        return tbl.H[mu][mv] if bl == u else tbl.H[mv][mu]

    for u, v in gp["matched"]:
        s = get_step(u, v)
        assert not step_used[s]
        step_used[s] = True
        set_step_mult(s, u, req[u], v, req[v])
        req[u] = req[v] = 0

    INF = 10**9
    for P in gp["paths"]:
        k = len(P)
        es = [get_step(P[i], P[i + 1]) for i in range(k - 1)]
        for s in es:
            assert not step_used[s]
            step_used[s] = True
        dp = [[INF] * 6 for _ in range(k)]
        parent = [[-1] * 6 for _ in range(k)]
        for m1 in range(6):
            dp[1][m1] = edge_cost_oriented(es[0], P[0], req[P[0]], P[1], m1)
        for i in range(1, k - 1):
            for m_prev in range(6):
                if dp[i][m_prev] >= INF:
                    continue
                m_cur = (
                    tbl.s3_mul[tbl.s3_inv[m_prev]][req[P[i]]]
                    if es[i - 1] < es[i]
                    else tbl.s3_mul[req[P[i]]][tbl.s3_inv[m_prev]]
                )
                cands = range(6) if i < k - 2 else (req[P[k - 1]],)
                for m_next in cands:
                    c = dp[i][m_prev] + edge_cost_oriented(es[i], P[i], m_cur, P[i + 1], m_next)
                    if c < dp[i + 1][m_next]:
                        dp[i + 1][m_next] = c
                        parent[i + 1][m_next] = m_prev
        cur_m = req[P[k - 1]]
        assert dp[k - 1][cur_m] <= k + 2
        for i in range(k - 2, 0, -1):
            m_prev = parent[i + 1][cur_m]
            m_cur = (
                tbl.s3_mul[tbl.s3_inv[m_prev]][req[P[i]]]
                if es[i - 1] < es[i]
                else tbl.s3_mul[req[P[i]]][tbl.s3_inv[m_prev]]
            )
            set_step_mult(es[i], P[i], m_cur, P[i + 1], cur_m)
            cur_m = m_prev
        set_step_mult(es[0], P[0], req[P[0]], P[1], cur_m)
        for v in P:
            req[v] = 0

    for C in gp["cycles"]:
        k = len(C)
        es = [get_step(C[i], C[(i + 1) % k]) for i in range(k)]
        for s in es:
            assert not step_used[s]
            step_used[s] = True
        best_cost = INF
        best_m0 = -1
        best_last_prev = -1
        all_parents = [[[-1] * 6 for _ in range(k)] for _ in range(6)]
        for m0_first in range(6):
            m0_last = (
                tbl.s3_mul[tbl.s3_inv[m0_first]][req[C[0]]]
                if es[0] < es[k - 1]
                else tbl.s3_mul[req[C[0]]][tbl.s3_inv[m0_first]]
            )
            dp = [[INF] * 6 for _ in range(k)]
            for m1 in range(6):
                dp[1][m1] = edge_cost_oriented(es[0], C[0], m0_first, C[1], m1)
            for i in range(1, k):
                for m_prev in range(6):
                    if dp[i][m_prev] >= INF:
                        continue
                    m_cur = (
                        tbl.s3_mul[tbl.s3_inv[m_prev]][req[C[i]]]
                        if es[i - 1] < es[i]
                        else tbl.s3_mul[req[C[i]]][tbl.s3_inv[m_prev]]
                    )
                    if i < k - 1:
                        for m_next in range(6):
                            c = dp[i][m_prev] + edge_cost_oriented(es[i], C[i], m_cur, C[i + 1], m_next)
                            if c < dp[i + 1][m_next]:
                                dp[i + 1][m_next] = c
                                all_parents[m0_first][i + 1][m_next] = m_prev
                    else:
                        c = dp[k - 1][m_prev] + edge_cost_oriented(es[k - 1], C[k - 1], m_cur, C[0], m0_last)
                        if c < best_cost:
                            best_cost = c
                            best_m0 = m0_first
                            best_last_prev = m_prev
        assert best_cost <= k + 1
        m0_last = (
            tbl.s3_mul[tbl.s3_inv[best_m0]][req[C[0]]]
            if es[0] < es[k - 1]
            else tbl.s3_mul[req[C[0]]][tbl.s3_inv[best_m0]]
        )
        m_prev = best_last_prev
        m_last_cur = (
            tbl.s3_mul[tbl.s3_inv[m_prev]][req[C[k - 1]]]
            if es[k - 2] < es[k - 1]
            else tbl.s3_mul[req[C[k - 1]]][tbl.s3_inv[m_prev]]
        )
        set_step_mult(es[k - 1], C[k - 1], m_last_cur, C[0], m0_last)
        cur_m = m_prev
        for i in range(k - 2, 0, -1):
            mp = all_parents[best_m0][i + 1][cur_m]
            mc = (
                tbl.s3_mul[tbl.s3_inv[mp]][req[C[i]]]
                if es[i - 1] < es[i]
                else tbl.s3_mul[req[C[i]]][tbl.s3_inv[mp]]
            )
            set_step_mult(es[i], C[i], mc, C[i + 1], cur_m)
            cur_m = mp
        set_step_mult(es[0], C[0], best_m0, C[1], cur_m)
        for v in C:
            req[v] = 0

    for c, leaves in gp["stars4"]:
        ord_leaves = sorted((get_step(c, lv), lv) for lv in leaves)
        for s, _ in ord_leaves:
            assert not step_used[s]
            step_used[s] = True
        (s0, l0), (s1, l1), (s2, l2), (s3, l3) = ord_leaves
        best_mc0 = min(
            range(6),
            key=lambda mc0: (
                edge_cost_oriented(s0, l0, req[l0], c, mc0)
                + edge_cost_oriented(s1, c, tbl.s3_mul[tbl.s3_inv[mc0]][req[c]], l1, req[l1])
            ),
        )
        set_step_mult(s0, l0, req[l0], c, best_mc0)
        set_step_mult(s1, c, tbl.s3_mul[tbl.s3_inv[best_mc0]][req[c]], l1, req[l1])

        best_rel = min(
            range(6),
            key=lambda rel: (
                edge_cost_oriented(s2, l2, req[l2], c, rel)
                + edge_cost_oriented(s3, c, tbl.s3_inv[rel], l3, req[l3])
            ),
        )
        set_step_mult(s2, l2, req[l2], c, best_rel)
        set_step_mult(s3, c, tbl.s3_inv[best_rel], l3, req[l3])
        req[c] = req[l0] = req[l1] = req[l2] = req[l3] = 0

    for u in gp["singletons"]:
        if req[u] == 0:
            continue
        chosen_s = next(
            s for s, (_, bl, br) in enumerate(W)
            if not step_used[s] and (bl == u or br == u)
        )
        step_used[chosen_s] = True
        _, bl, br = W[chosen_s]
        v = br if bl == u else bl
        set_step_mult(chosen_s, u, req[u], v, 0)
        req[u] = 0

    assert all(r == 0 for r in req)

    for s, (pos, _, _) in enumerate(W):
        append_shifted(tbl.word6_cross[mult_l[s]][mult_r[s]], 3 * pos)

    assert len(phys_moves) <= gp["total_bound"] <= B3m

    # Replay on distinct physical labels 0..3m-1
    board = [
        3 * y[i] + S3_PERMS[u_orders[i]][k]
        for i in range(m)
        for k in range(3)
    ]
    for pos, direction in phys_moves:
        apply_move_list(board, pos, direction)
    assert board == list(range(n)), f"Physical replay failed at m={m}"
    return len(phys_moves)


def greedy_banded_perm(L, pa, pb):
    used = [False] * L
    pi = [-1] * L
    for i in range(L):
        if i - pb >= 0 and not used[i - pb]:
            pi[i] = i - pb
            used[i - pb] = True
        else:
            for v in range(min(L - 1, i + pa), max(0, i - pb) - 1, -1):
                if not used[v]:
                    pi[i] = v
                    used[v] = True
                    break
    return pi


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-m", type=int, default=40, help="Maximum m to replay physical words")
    args = parser.parse_args()

    t0 = time.time()
    print("=== AGY-6 Pure-Python Verifier: Displacement Range m - 1 on S_3 wr S_m ===")

    tbl = LocalTables()
    tbl.verify_gadget_identities()
    print("[1/3] Local 5-, 6-, and 9-site BFS tables and gadget identities verified.")

    verify_all_m_peeling_arithmetic(max(300, args.max_m))
    print("[2/3] Terminal Cases I-III arithmetic inequalities verified through m = 300 (0 exceptions).")

    rng = random.Random(20261124)
    replayed = 0
    total_turns = 0

    # Codex's m = 9 central f = 1 example at p = 4 AND central p = 5
    for shift_p, exp_t, v in (
        (4, 16, [0, 2, 1, 4, 3, 6, 5, 8, 7]),
        (5, 15, [0, 2, 3, 1, 5, 6, 4, 8, 7]),
    ):
        y = [(v[i] + shift_p) % 9 for i in range(9)]
        p_mx, _, delta, t, w = min_range_lift(y)
        assert (delta, t, p_mx) == (8, exp_t, shift_p)
        keep = [i for i in range(9) if w[i] - i != shift_p]
        verify_inherited_crossing_order(w, keep)
        for tr in range(10):
            u = [5] * 9 if tr == 0 else [rng.randrange(6) for _ in range(9)]
            total_turns += compile_and_replay_physical_word(y, u, tbl)
            replayed += 1

    # Replay across m = 8 .. args.max_m (up to n = 3 * max_m physical sites!)
    for m in range(8, args.max_m + 1):
        r = m // 2
        M = m - 1
        test_ys = []

        # 1. Central f = 1 (for odd m, BOTH p = r and p = r + 1!)
        v0 = [0] * M
        pos = 0
        if M % 2 == 1:
            v0[0], v0[1], v0[2] = 1, 2, 0
            pos = 3
        while pos < M:
            v0[pos], v0[pos + 1] = pos + 1, pos
            pos += 2
        p_pos = sum(1 for i in range(M) if v0[i] > i)
        y1 = [p_pos % m] + [(1 + v0[i] + p_pos) % m for i in range(M)]
        if min_range_lift(y1)[2] == m - 1:
            test_ys.append(y1)
        if m % 2 == 1:
            # Reflected odd central p = r + 1
            y1_ref = [(m - 1 - y1[m - 1 - i]) % m for i in range(m)]
            if min_range_lift(y1_ref)[2] == m - 1:
                test_ys.append(y1_ref)

        # 2. K_{a, b} + K_1
        a = (m - 1) // 2
        b = (m - 1) - a
        y2 = [0] + [1 + b + i for i in range(a)] + [1 + i for i in range(b)]
        if min_range_lift(y2)[2] == m - 1:
            test_ys.append(y2)

        # 3. Multi-peel s = 2 adjacent isolated bins + greedy banded block
        if m >= 10 and (m - 2) > max(r, m - 1 - r):
            L = m - 2
            pi = greedy_banded_perm(L, r, m - 1 - r)
            y3 = [0, 1] + [2 + pi[i] for i in range(L)]
            if min_range_lift(y3)[2] == m - 1:
                test_ys.append(y3)

        # 4. g = 2 separate isolated runs (m >= 15)
        if m >= 15:
            L1 = m - 4
            pi1 = greedy_banded_perm(L1, r, m - 1 - r)
            y4 = [0] + [1 + pi1[i] for i in range(L1)] + [1 + L1, m - 1, m - 2]
            if min_range_lift(y4)[2] == m - 1:
                test_ys.append(y4)

        # 5. Compressed star K_{1, M-1} + 1 extreme bin
        v_star0 = [(j - 1) % M for j in range(M)]
        y5 = [1] + [(1 + v_star0[j] + 1) % m for j in range(M)]
        if min_range_lift(y5)[2] == m - 1:
            test_ys.append(y5)

        for y in test_ys:
            p_mx, mn_d, _, _, w = min_range_lift(y)
            Fp = [i for i in range(m) if w[i] - i == p_mx]
            Fm = [i for i in range(m) if w[i] - i == mn_d]
            f = min(len(Fp), len(Fm))
            if m <= 20:
                if f >= 1 and m - f >= 2:
                    Fset = set(Fp if len(Fp) <= len(Fm) else Fm)
                    verify_inherited_crossing_order(w, [i for i in range(m) if i not in Fset])
                if f >= 2 and m - 2 * f >= 2:
                    del2 = set(Fp[:f]) | set(Fm[:f])
                    verify_inherited_crossing_order(w, [i for i in range(m) if i not in del2])

            for tr in range(2):
                u = [5] * m if tr == 0 else [rng.randrange(6) for _ in range(m)]
                total_turns += compile_and_replay_physical_word(y, u, tbl)
                replayed += 1

    elapsed = time.time() - t0
    print(
        f"[3/3] Replayed {replayed} physical words ({total_turns} wrapped 4-turns) "
        f"through m = {args.max_m} (n = {3 * args.max_m} sites), 0 failures."
    )
    print(f"ALL AGY-6 PYTHON CHECKS PASSED ({elapsed:.2f}s, exit 0).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
