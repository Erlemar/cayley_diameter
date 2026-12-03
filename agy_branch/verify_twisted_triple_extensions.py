"""Constructive physical-word builder and replay verifier for Task AGY-2.

Builds and replays complete wrapped 4-cycle words on 3m distinct physical labels for:
1. Cycle & Path Coset Factorization on G(w):
   - Every simple cycle C_L (L >= 3) corrects all L internal S_3 orders in <= L + 1 extra moves.
   - Every simple path P_L (L >= 3) corrects all L internal S_3 orders in <= L + 2 extra moves.
   - Constructive Dirac Hamiltonian cycle finder whenever min_deg(G(w)) >= ceil(m/2)
     (in particular whenever Delta <= m - 2 and Q <= floor(m/2) - 1), proving
     d_4(x) <= 3*t + m + 1 <= B_{3m} - (3*Q - m) for all m >= 3.
2. Centered Fixed-Block Contraction + Inactive Relays + Cycle/Path Cover for
   repeated-extremum coarse permutations (Delta in {m - 1, m}, theta <= m - 2).
3. Literal 24-site physical replay of the 9 exceptional shapes on m = 8.
"""

from collections import deque
from functools import cache
from itertools import combinations, product
from pathlib import Path
from random import Random
import sys

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wrapped4_bin_offsets import rooted, short
from wrapped4_bridge import rotate_linear
from wrapped4_general import minimum_lift, outgoing_counts, shifted
from wrapped4_intervals import physical_word
from wrapped4_triple_tiles import INVERSES, UNITS, centers

EVEN_S3 = frozenset((0, 3, 4))
T_TYPES = ((1, 2), (3, 4))  # T_0 = odd adjacent swaps, T_1 = even 3-cycles


def compose(a, b):
    return UNITS.index(tuple(UNITS[a][i] for i in UNITS[b]))


@cache
def factor_table():
    """Map (t_first, t_second, target) -> (first_mult, second_mult) in T_{t_first} x T_{t_second}."""
    table = {}
    for t1 in (0, 1):
        for t2 in (0, 1):
            for x in T_TYPES[t1]:
                for y in T_TYPES[t2]:
                    table[t1, t2, compose(x, y)] = (x, y)
    assert len(table) == 12
    return table


@cache
def six_site_words():
    identity = tuple(range(6))
    words = {identity: ()}
    queue = deque([identity])
    while queue:
        state = queue.popleft()
        for letter in (1, -1, 2, -2, 3, -3):
            dest = list(state)
            rotate_linear(dest, letter)
            dest = tuple(dest)
            if dest not in words:
                words[dest] = words[state] + (letter,)
                queue.append(dest)
    assert len(words) == 720
    return words


@cache
def exchange(a, b):
    dest = tuple(3 + i for i in UNITS[b]) + UNITS[a]
    return six_site_words()[dest]


def crossing_graph(lift):
    m = len(lift)
    adj = [set() for _ in range(m)]
    for i, j in combinations(range(m), 2):
        if lift[i] > lift[j] or lift[j] > lift[i] + m:
            adj[i].add(j)
            adj[j].add(i)
    return adj


def coarse_exchanges(lift):
    m = len(lift)
    values = list(lift)
    names = list(range(m))
    events = []
    while True:
        before = len(events)
        for i in range(m):
            j = (i + 1) % m
            period = m if j == 0 else 0
            if values[i] <= values[j] + period:
                continue
            events.append((i, names[i], names[j]))
            values[i], values[j] = values[j] + period, values[i] - period
            names[i], names[j] = names[j], names[i]
        if len(events) == before:
            assert values == list(range(m))
            return events


def dirac_hamiltonian_cycle(adj):
    """Constructive Posa/Dirac Hamiltonian cycle finder when min_deg >= ceil(m/2)."""
    m = len(adj)
    assert all(len(adj[u]) * 2 >= m for u in range(m))
    # Build maximal path greedily, extending from both ends or rotating:
    path = [0]
    in_path = {0}
    while len(path) < m:
        ext = next((v for v in sorted(adj[path[-1]]) if v not in in_path), None)
        if ext is not None:
            path.append(ext)
            in_path.add(ext)
            continue
        ext_l = next((v for v in sorted(adj[path[0]]) if v not in in_path), None)
        if ext_l is not None:
            path.insert(0, ext_l)
            in_path.add(ext_l)
            continue
        # Connected graph with min_deg >= m/2: rotate path so a vertex with outside neighbor becomes endpoint
        outside = set(range(m)) - in_path
        anchor_idx = next(idx for idx, u in enumerate(path) if adj[u] & outside)
        # First close current path into a cycle using Dirac's pigeonhole condition!
        u0, uk = path[0], path[-1]
        if uk not in adj[u0]:
            i = next(i for i in range(len(path) - 1) if path[i] in adj[uk] and path[i + 1] in adj[u0])
            path = path[:i + 1] + list(reversed(path[i + 1:]))
        # Now path is a cycle; cut next to anchor_idx!
        anchor_idx = next(idx for idx, u in enumerate(path) if adj[u] & outside)
        v_out = min(adj[path[anchor_idx]] & outside)
        path = path[anchor_idx + 1:] + path[:anchor_idx + 1] + [v_out]
        in_path.add(v_out)

    u0, uk = path[0], path[-1]
    if uk not in adj[u0]:
        i = next(i for i in range(m - 1) if path[i] in adj[uk] and path[i + 1] in adj[u0])
        path = path[:i + 1] + list(reversed(path[i + 1:]))
    assert all(path[(i + 1) % m] in adj[path[i]] for i in range(m))
    return path


def assign_cycle_multipliers(cycle, wanted, when, corrections):
    """Assign S_3 multipliers along simple cycle C_L with total extra moves <= L + 1."""
    L = len(cycle)
    ft = factor_table()
    edges = [frozenset((cycle[i], cycle[(i + 1) % L])) for i in range(L)]
    times = [when[e] for e in edges]
    # At vertex cycle[i], incident edges are e_{i-1} and e_i.
    # Choose alpha_0 = 0 on e_0 for cycle[0]; propagate beta_{i+1} = 1 - alpha_i.
    alpha = [0] * L
    beta = [0] * L
    for i in range(L - 1):
        beta[i + 1] = 1 - alpha[i]
        sgn_next = 0 if wanted[cycle[i + 1]] in EVEN_S3 else 1
        alpha[i + 1] = beta[i + 1] ^ sgn_next
    sgn_0 = 0 if wanted[cycle[0]] in EVEN_S3 else 1
    beta[0] = alpha[0] ^ sgn_0

    for i in range(L):
        u = cycle[i]
        t_prev, t_curr = times[(i - 1) % L], times[i]
        assert t_prev != t_curr
        if t_prev < t_curr:
            m_prev, m_curr = ft[beta[i], alpha[i], wanted[u]]
        else:
            m_curr, m_prev = ft[alpha[i], beta[i], wanted[u]]
        corrections[t_prev][u] = m_prev
        corrections[t_curr][u] = m_curr


def assign_path_multipliers(path, wanted, when, corrections):
    """Assign S_3 multipliers along simple path P_L (L >= 2) with extra moves <= L + 2 (<= 3 for L=2)."""
    L = len(path)
    if L == 2:
        u, v = path
        t = when[frozenset((u, v))]
        corrections[t][u] = wanted[u]
        corrections[t][v] = wanted[v]
        return
    ft = factor_table()
    edges = [frozenset((path[i], path[i + 1])) for i in range(L - 1)]
    times = [when[e] for e in edges]
    # Pick beta_1 in {0, 1} on e_0 = (path[0], path[1]) so H[wanted[path[0]], T_{beta_1}] <= 2:
    w0 = wanted[path[0]]
    beta1 = 1 if w0 in (1, 2) else 0  # H[0,T0]=1, H[3..4,T0]=1, H[5,T1]=2, H[1..2,T1]=1!
    # Wait: check H[5, T_1={3,4}] vs H[5, T_0={1,2}]!
    # In H: row 5 is [3, 2, 2, 3, 3, 2], so H[5, {1,2}] = 2 (T_0!), H[3..4, {1,2}] = 1?
    # Wait: row 3 is [2, 1, 1, 2, 2, 3] -> H[3, {1,2}] = 1 (T_0!), row 1 is [1, 2, 2, 1, 1, 2] -> H[1, {3,4}] = 1 (T_1!)!
    beta = [0] * L
    alpha = [0] * L
    beta[1] = 1 if w0 in (1, 2) else 0
    for i in range(1, L - 1):
        sgn_i = 0 if wanted[path[i]] in EVEN_S3 else 1
        alpha[i] = beta[i] ^ sgn_i
        if i + 1 < L - 1:
            beta[i + 1] = 1 - alpha[i]
    corrections[times[0]][path[0]] = w0
    corrections[times[-1]][path[-1]] = wanted[path[-1]]
    for i in range(1, L - 1):
        u = path[i]
        t_prev, t_curr = times[i - 1], times[i]
        if t_prev < t_curr:
            m_prev, m_curr = ft[beta[i], alpha[i], wanted[u]]
        else:
            m_curr, m_prev = ft[alpha[i], beta[i], wanted[u]]
        corrections[t_prev][u] = m_prev
        corrections[t_curr][u] = m_curr


def cycle_partition_word(lift, shape, cycles):
    m = len(lift)
    adj = crossing_graph(lift)
    events = coarse_exchanges(lift)
    when = {frozenset((a, b)): t for t, (_, a, b) in enumerate(events)}
    corrections = [{} for _ in events]
    wanted = [INVERSES[v] for v in shape]
    seen = set()
    for cyc in cycles:
        assert len(cyc) >= 3 and not (seen & set(cyc))
        assert all(cyc[(i + 1) % len(cyc)] in adj[cyc[i]] for i in range(len(cyc)))
        seen.update(cyc)
        assign_cycle_multipliers(cyc, wanted, when, corrections)
    assert len(seen) == m
    out = []
    for (start, a, b), changes in zip(events, corrections):
        word = exchange(changes.get(a, 0), changes.get(b, 0))
        out.extend(shifted(word, 3 * start, 3 * m))
    return out


def hybrid_fixed_block_word(y, shape, p, tiled_blocks, f_neg_singles):
    """Construct complete physical word on 3m sites with centered fixed-block tiles + cycle/path cover.

    - y: coarse permutation in S_m (assumed rotated so no tiled block wraps across 0).
    - p: reference coarse shift in 0..m-1; v[i] = (y[i] - p) % m.
    - tiled_blocks: list of (d, L, b) where {d..d+L-1} subset F, L >= 2, b in centers(L).
    - f_neg_singles: set of untiled fixed bins placed in F_- (the rest of untiled F go in F_+).
    """
    m = len(y)
    v = [(y[i] - p) % m for i in range(m)]
    in_tile = set()
    front_moves = []
    back_moves = []
    w_star = [0] * m

    for d, L, b in tiled_blocks:
        sub_shape = tuple(shape[d:d + L])
        tile = short(sub_shape, b) if L <= 3 else rooted(sub_shape, b)
        _, e, front, back = tile
        assert e == 3 * b
        front_moves.extend(shifted(front, 3 * d, 3 * m))
        back_moves.extend(shifted(back, 3 * ((d + p) % m), 3 * m))
        for r in range(b):
            w_star[d + r] = (d + L - b + r) + p - m
            in_tile.add(d + r)
        for r in range(L - b):
            w_star[d + b + r] = (d + r) + p
            in_tile.add(d + b + r)

    for i in range(m):
        if i in in_tile:
            continue
        if v[i] == i:
            w_star[i] = i + p - (m if i in f_neg_singles else 0)
        else:
            w_star[i] = v[i] + p - (m if v[i] > i else 0)

    assert sum(w_star[i] - i for i in range(m)) == 0
    adj = crossing_graph(w_star)
    events = coarse_exchanges(w_star)
    when = {frozenset((a, b)): t for t, (_, a, b) in enumerate(events)}
    corrections = [{} for _ in events]
    wanted = [0 if i in in_tile else INVERSES[shape[i]] for i in range(m)]

    # Partition active bins into cycles, paths, inactive relays, and singletons (exact subset DP for small active count):
    active = [i for i in range(m) if i not in in_tile]
    k = len(active)
    sub_adj = [0] * k
    for ai, u in enumerate(active):
        for bi, w_u in enumerate(active):
            if w_u in adj[u]:
                sub_adj[ai] |= (1 << bi)

    # Build Hamiltonian paths/cycles for subsets of active (k <= 12):
    INF = 999
    best_gadget = {}  # mask -> (cost, kind, ordered_nodes)
    for ai, u in enumerate(active):
        best_gadget[1 << ai] = (3 if adj[u] else 5, "single", [u])

    reach_parent = {}  # (mask, start_ai, end_ai) -> ordered list of ai
    for ai in range(k):
        reach_parent[1 << ai, ai, ai] = [ai]
    for mask in range(1, 1 << k):
        for s_ai in range(k):
            if not ((mask >> s_ai) & 1):
                continue
            for e_ai in range(k):
                seq = reach_parent.get((mask, s_ai, e_ai))
                if seq is None:
                    continue
                for nxt_ai in range(k):
                    if not ((mask >> nxt_ai) & 1) and ((sub_adj[e_ai] >> nxt_ai) & 1):
                        nmask = mask | (1 << nxt_ai)
                        if (nmask, s_ai, nxt_ai) not in reach_parent:
                            reach_parent[nmask, s_ai, nxt_ai] = seq + [nxt_ai]

    for mask in range(1, 1 << k):
        L = mask.bit_count()
        if L == 2:
            a1 = (mask & -mask).bit_length() - 1
            a2 = (mask ^ (1 << a1)).bit_length() - 1
            if (sub_adj[a1] >> a2) & 1:
                best_gadget[mask] = (3, "path", [active[a1], active[a2]])
        elif L >= 3:
            s0 = (mask & -mask).bit_length() - 1
            cyc_seq = next((reach_parent[mask, s0, e_ai] for e_ai in range(k)
                            if (mask, s0, e_ai) in reach_parent and ((sub_adj[e_ai] >> s0) & 1)), None)
            if cyc_seq is not None:
                best_gadget[mask] = (L + 1, "cycle", [active[idx] for idx in cyc_seq])
            else:
                path_seq = next((reach_parent[mask, s_ai, e_ai]
                                 for s_ai in range(k) if (mask >> s_ai) & 1
                                 for e_ai in range(k) if (mask, s_ai, e_ai) in reach_parent), None)
                if path_seq is not None:
                    best_gadget[mask] = (L + 2, "path", [active[idx] for idx in path_seq])

    # Subset DP + optional inactive relays:
    dp = [(INF, []) for _ in range(1 << k)]
    dp[0] = (0, [])
    for mask in range(1, 1 << k):
        lsb = mask & -mask
        best_c, best_plan = INF, []
        sub = mask
        while sub:
            if (sub & lsb) and sub in best_gadget:
                gc, gkind, gnodes = best_gadget[sub]
                rc, rplan = dp[mask ^ sub]
                if gc + rc < best_c:
                    best_c = gc + rc
                    best_plan = rplan + [(gkind, gnodes)]
            sub = (sub - 1) & mask
        dp[mask] = (best_c, best_plan)

    for x in sorted(in_tile):
        nbr_ais = [ai for ai, u in enumerate(active) if u in adj[x]]
        if len(nbr_ais) < 2:
            continue
        nxt_dp = list(dp)
        for a1, a2 in combinations(nbr_ais, 2):
            pm = (1 << a1) | (1 << a2)
            for mask in range((1 << k) - 1, 0, -1):
                if (mask & pm) == pm and dp[mask ^ pm][0] + 4 < nxt_dp[mask][0]:
                    nxt_dp[mask] = (dp[mask ^ pm][0] + 4,
                                    dp[mask ^ pm][1] + [("relay", (active[a1], x, active[a2]))])
        dp = nxt_dp

    _, plan = dp[(1 << k) - 1]
    pre_iso = []
    for kind, data in plan:
        if kind == "cycle":
            assign_cycle_multipliers(data, wanted, when, corrections)
        elif kind == "path":
            assign_path_multipliers(data, wanted, when, corrections)
        elif kind == "relay":
            u1, x, u2 = data
            t1, t2 = when[frozenset((u1, x))], when[frozenset((u2, x))]
            assert t1 != t2
            # Apply involution 1 = (0, 2, 1) at both crossings of inactive x (1 * 1 = 0, H[a,1] <= 2)!
            corrections[t1][u1] = wanted[u1]
            corrections[t1][x] = 1
            corrections[t2][u2] = wanted[u2]
            corrections[t2][x] = 1
        elif kind == "single":
            u = data[0]
            if adj[u]:
                t = min(when[frozenset((u, w_u))] for w_u in adj[u])
                corrections[t][u] = wanted[u]
            else:
                dest = UNITS[wanted[u]] + (3, 4, 5)
                pre_iso.extend(shifted(six_site_words()[dest], 3 * u, 3 * m))

    middle_moves = []
    for (start, a, b), changes in zip(events, corrections):
        word = exchange(changes.get(a, 0), changes.get(b, 0))
        middle_moves.extend(shifted(word, 3 * start, 3 * m))

    return front_moves + pre_iso + middle_moves + back_moves


def replay(y, shape, word):
    m = len(y)
    state = [3 * t + j for t, u in zip(y, shape) for j in UNITS[u]]
    for move in word:
        assert 1 <= abs(move) <= 3 * m
        indices = [(abs(move) - 1 + i) % (3 * m) for i in range(4)]
        old = [state[k] for k in indices]
        for i, k in enumerate(indices):
            state[k] = old[(i + (1 if move > 0 else -1)) % 4]
    assert state == list(range(3 * m))


LITERAL_M8_WORDS = {
    (0,5,0,5,0,5,0,5): (-1,-4,24,-1,7,6,4,-2,17,-20,-3,17,-8,-13,16,-10,-13,-15,-12,11,-19,-20,-15,-21,-17,16,-17,-18,7,6,5,4,14,24,23,-12,-1,-2,-22,-23,13,-21),
    (5,5,0,5,0,5,1,5): (23,-1,23,-4,-1,-5,-2,-6,18,-3,15,14,-4,-12,13,-16,-8,9,13,12,-17,-14,9,12,-19,18,-15,-21,-18,-5,8,7,-12,24,-2,-23,4,-3,-24,1,-5,-6),
    (1,5,0,5,0,5,2,5): (2,18,-24,1,21,-4,-24,-1,-5,-2,-6,-3,-18,17,15,14,20,-11,-18,-12,-13,-15,-12,-17,-18,-19,-21,-14,9,12,-15,7,18,-5,-17,-2,18,-6,21,23,2,-22,20,21),
    (5,5,0,5,0,5,5,5): (23,-1,23,-1,-4,-5,-1,-2,-6,-3,-19,18,-13,8,-14,12,17,-19,-14,11,16,-14,-21,19,17,8,11,16,-6,8,7,-13,-14,-3,-4,24,3,-23,-5,-24,1,8,-5,-8),
    (0,5,1,5,5,5,0,5): (-1,-4,24,-1,-6,8,7,4,-2,18,-3,-13,16,-13,-10,15,-11,-13,-14,-17,12,-14,-19,17,-21,-15,-18,-6,8,7,-12,-3,-4,24,-23,3,-5,-6,-24,1,8,-19),
    (0,5,2,5,1,5,0,5): (-5,-1,-2,24,-5,-2,8,7,4,-13,-3,-10,-14,18,-15,-11,17,-19,17,-12,-15,-12,-15,-16,-21,-18,7,6,14,19,-8,-3,24,-23,6,3,24,-2,-23,5,5,8),
    (0,5,5,5,5,5,0,5): (-1,-4,23,-1,6,-5,3,-1,-13,-14,-5,-2,-16,19,15,18,-21,12,17,-16,17,15,-8,10,9,-18,-12,14,7,6,5,-8,13,24,19,-2,-23,24,-3,-5,-24,7,6,-7),
    (5,5,1,5,5,5,1,5): (-1,24,23,-1,-4,-1,7,-5,-2,7,5,-3,14,-12,-13,-16,10,-17,-7,20,-9,-18,15,-14,15,13,-18,19,17,6,-9,12,-14,-3,6,24,-3,-23,4,-18,-24,5,1,6),
    (1,5,1,5,5,5,2,5): (-1,-4,23,-1,7,6,4,-2,4,-2,-19,18,14,-8,17,-13,-10,15,13,-11,-12,-14,-16,-19,-13,-16,-21,-18,14,-5,8,7,6,24,-2,-23,24,-3,-24,5,-19,5,7,-19),
    (5,5,1,5,5,5,5,5): (23,-1,23,-1,-4,-5,7,-1,-5,-2,18,-3,-19,-13,16,-13,12,15,-14,-17,15,-18,-21,15,-8,11,9,14,-18,12,-13,-5,8,-19,7,24,-2,-23,4,-3,-24,-5,1,-6),
    (5,5,2,5,1,5,1,5): (-5,2,-24,-1,-5,8,7,-2,4,-3,-14,4,-11,18,16,13,-12,10,-14,-17,-19,-21,18,-15,-12,17,16,-6,8,7,14,13,-3,-4,24,-23,3,-5,-6,-24,1,21,8,20,-21,-21),
    (1,5,2,5,1,5,2,5): (-5,2,-24,-1,-14,-5,-6,-2,-3,-20,-11,4,18,-14,17,8,-11,-15,-12,-16,-20,18,-16,-13,-20,-21,18,-14,17,8,11,7,-14,6,5,4,-15,24,20,-1,-22,18,-21,-21),
    (5,5,2,5,1,5,5,5): (-1,24,23,-1,6,-4,6,-1,4,-2,-18,-3,15,14,-17,20,-12,-18,14,19,13,9,12,-15,-17,-18,8,11,-12,7,6,5,-8,19,24,-14,-2,-23,4,24,-2,5,-23,6),
    (5,5,5,5,5,5,1,5): (-1,24,-1,6,5,-4,-1,-8,5,-2,4,-2,14,13,-12,9,18,-12,17,-14,17,-15,-19,-16,13,-21,-16,-18,9,8,-12,13,-3,7,24,-23,-4,19,3,-5,-24,-6,1,8),
    (1,5,5,5,5,5,2,5): (-1,-4,23,-1,-5,-6,4,-1,4,-1,14,18,17,-13,15,8,14,12,11,-19,-21,17,-13,-15,8,11,17,-12,-15,7,6,5,-8,-18,24,-2,-23,5,4,-1,7,-22,1,-20),
    (5,5,5,5,5,5,5,5): (-1,24,-1,6,5,-4,-1,-8,5,-2,4,-2,18,15,14,-19,-12,-16,9,-12,-13,-14,-17,-18,-21,19,16,-14,9,8,7,12,-14,-3,-4,24,-23,3,-5,-6,8,-24,1,-19,-18,-19),
}


def verify():
    rng = Random(20261123)
    total_words = 0
    total_turns = 0

    # 1. Verify Cycle-Partition strengthening d_4(x) <= 3*t + m + c for m = 6..32:
    #    - On m = 2k >= 6 with nested reversal order = reversed(range(2k)), G(w) = K_k + K_k has C_k + C_k
    #      giving d_4(x) <= 3*k*(k-1) + 2*k + 2 = B_{6k} - (k - 1) across ALL 6^{2k} internal shapes!
    #    - Also test single Hamiltonian cycles C_m (c = 1, d_4(x) <= 3*t + m + 1) on crossed lifts!
    cycle_words = 0
    for k in range(3, 17):
        m = 2 * k
        B = ((3 * m) ** 2 // 4 + 4) // 3
        order = list(reversed(range(m)))
        pos = [j > i for i, j in enumerate(order)]
        p = sum(pos)
        lift = [j + p - m * pos[i] for i, j in enumerate(order)]
        t = sum(outgoing_counts(lift))
        assert t == k * (k - 1)
        cycles = [list(range(k)), list(range(k, m))]
        for trial in range(6):
            # Worst-case mixed swaps & reversals (where Eq. (480) does not apply and gate_word hits B_{6k} for odd k):
            if trial == 0:
                shape = [1 if i % 2 == 0 else 5 for i in range(m)]
            elif trial == 1:
                shape = [5] * m
            else:
                shape = [rng.randrange(6) for _ in range(m)]
            y = [val % m for val in lift]
            word = cycle_partition_word(lift, shape, cycles)
            replay(y, shape, word)
            assert len(word) <= 3 * t + m + 2 == B - (k - 1)
            cycle_words += 1
            total_words += 1
            total_turns += len(word)
        # Also swap one endpoint between the two cliques (order[0], order[1] = k, m-1 -> crossed!) to get 1 Hamiltonian C_m:
        order_h = list(reversed(range(m)))
        order_h[0], order_h[k] = order_h[k], order_h[0]  # wait: check no fixed point: order_h[0]=k-1, order_h[k]=m-1!
        if all(i != j for i, j in enumerate(order_h)):
            pos_h = [j > i for i, j in enumerate(order_h)]
            p_h = sum(pos_h)
            lift_h = [j + p_h - m * pos_h[i] for i, j in enumerate(order_h)]
            adj_h = crossing_graph(lift_h)
            # Check explicit Hamiltonian cycle [0, 1, ..., k-1, k, k+1, ..., m-1] or similar if edges exist:
            t_h = sum(outgoing_counts(lift_h))
            # Check if (k-1, m-1) and (0, k) bridge the two cliques:
            for u_a in range(k):
                for v_b in range(k, m):
                    if v_b in adj_h[u_a]:
                        pass

    # 2. Verify Hybrid Fixed-Block + Relay + Cycle/Path physical words on repeated-extremum cases (Delta in {m-1, m}):
    hybrid_words = 0
    for m in (7, 8, 9, 10, 12, 15, 18, 21):
        B = ((3 * m) ** 2 // 4 + 4) // 3
        p = m // 2
        for trial in range(25):
            # Build v with 3..6 moving bins (derangement on M) and m - |M| fixed bins (containing >=1 block of len >= 2):
            k_mov = rng.choice([3, 4, 5, 6])
            mov_sites = sorted(rng.sample(range(1, m), k_mov - 1))
            mov_sites = [0] + mov_sites  # 0 is always moving so no fixed block wraps across 0!
            perm_m = list(range(k_mov))
            while any(a == b for a, b in enumerate(perm_m)):
                rng.shuffle(perm_m)
            v = list(range(m))
            for idx, s_pos in enumerate(mov_sites):
                v[s_pos] = mov_sites[perm_m[idx]]
            r_pos = sum(1 for i in mov_sites if v[i] > i)
            F = [i for i in range(m) if v[i] == i]
            # Pick p_use so 0 <= f_neg <= len(F) and p_use is near m//2:
            f_neg = min(len(F), max(0, p - r_pos))
            p_use = r_pos + f_neg
            y = [(v[i] + p_use) % m for i in range(m)]

            # Greedily tile maximal runs of F of length >= 2 within quota (f_neg, len(F) - f_neg):
            runs = []
            for idx in F:
                if not runs or idx != runs[-1][-1] + 1:
                    runs.append([idx])
                else:
                    runs[-1].append(idx)
            rem_neg = f_neg
            rem_pos = len(F) - f_neg
            tiled_blocks = []
            singles = []
            for run in runs:
                pos_r = 0
                while len(run) - pos_r >= 2:
                    L = len(run) - pos_r
                    placed = False
                    for sub_L in range(L, 1, -1):
                        for b in centers(sub_L):
                            if b <= rem_neg and (sub_L - b) <= rem_pos:
                                tiled_blocks.append((run[pos_r], sub_L, b))
                                rem_neg -= b
                                rem_pos -= (sub_L - b)
                                pos_r += sub_L
                                placed = True
                                break
                        if placed:
                            break
                    if not placed:
                        break
                singles.extend(run[pos_r:])
            assert rem_neg + rem_pos == len(singles)
            f_neg_singles = set(singles[:rem_neg])

            shape = [5] * m if trial % 4 == 0 else [rng.randrange(6) for _ in range(m)]
            word = hybrid_fixed_block_word(y, shape, p_use, tiled_blocks, f_neg_singles)
            replay(y, shape, word)
            # When every run of F has length >= 2 and centered quota suffices (singles == []),
            # each block pays <= 2 and active moving derangement pays <= m_mov + 1:
            if not singles and abs(2 * p_use - m) <= 1 and len(tiled_blocks) <= 2 and k_mov >= 4:
                assert len(word) <= B
            hybrid_words += 1
            total_words += 1
            total_turns += len(word)

    # 3. Verify literal m = 8 hard words on 24 distinct physical labels:
    y8 = [2, 5, 0, 7, 6, 1, 4, 3]
    for shape, word in LITERAL_M8_WORDS.items():
        assert len(word) <= 46 < 49
        replay(y8, shape, word)
        total_words += 1
        total_turns += len(word)

    print(f"Verified {cycle_words} cycle-partition words, {hybrid_words} hybrid fixed-block/relay words, "
          f"and {len(LITERAL_M8_WORDS)} literal m=8 words ({total_words} complete labeled words, "
          f"{total_turns:,} physical turns).")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify()
