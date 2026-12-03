"""Abstract right-jump game for lifts without same-type crossings, second version.

Particles = right-movers in cyclic order.  State of a particle: need nu (code mod 3), gap residue gamma (number of
left-movers after it, mod 3).  m = number of free triples of left-movers (they can be moved backwards around the
ring by hops, so only their number matters).  A pending pair (C, A) means: C stands directly before A among the
particles, A has already passed C in a move of type 2, and C still has to pass A (a perfect move).

Moves
  T   three consecutive particles with gaps 0, 0 and a left-mover after the third: needs -1 each (free)
  H   half pair hop: A (stagger s = gap of A) passes its successor C; needs 2 - s left-movers after C;
      needs +1 on both; C now stands before A, pending (cost 2)
  R   return: a pending C with x = gap of C passes A; needs 2 - x left-movers after A (free)
Goal: all needs 0 and m >= 1 (then the sweep lemma finishes; pending pairs are absorbed by the sweep).

game(nu, gam, m0, cap) returns the least cost <= cap, or None.
"""
import heapq


def _add(g, k):
    """add k (0..3) to a residue; returns (new residue, number of triples created)"""
    t = g + k
    return t % 3, t // 3


def _take(g, k, m):
    """take k left-movers from a gap of residue g, using a free triple if necessary;
    returns (new residue, new m) or None"""
    if g >= k:
        return g - k, m
    if m >= 1:
        return g + 3 - k, m - 1
    return None


def game(nu, gam, m0, cap, mcap=3, want_path=False, use_T=True):
    a = len(nu)
    start = (tuple(range(a)), tuple(nu), tuple(gam), frozenset(), min(m0, mcap))
    dist = {start: 0}
    par = {start: None}
    pq = [(0, 0, start)]
    cnt = 0
    while pq:
        d, _, st = heapq.heappop(pq)
        if d > dist[st]:
            continue
        order, nu_, g_, pend, m = st
        if not any(nu_) and m >= 1:
            if not want_path:
                return d
            path = []
            cur = st
            while par[cur] is not None:
                cur, lab = par[cur]
                path.append(lab)
            return d, list(reversed(path)), st
        if d > cap:
            return None

        def push(o2, n2, g2, p2, m2, cost, lab=None):
            nonlocal cnt
            s2 = (tuple(o2), tuple(n2), tuple(g2), p2, min(m2, mcap))
            if d + cost <= cap and d + cost < dist.get(s2, 1 << 30):
                dist[s2] = d + cost
                par[s2] = (st, lab)
                cnt += 1
                heapq.heappush(pq, (d + cost, cnt, s2))

        for i in range(a):
            j, k, pr = (i + 1) % a, (i + 2) % a, (i - 1) % a
            # T on positions i, j, k of the current order
            if use_T and a >= 3 and g_[i] == 0 and g_[j] == 0:
                r = _take(g_[k], 1, m)
                if r is not None:
                    n2 = list(nu_); g2 = list(g_)
                    for q in (i, j, k):
                        n2[q] = (n2[q] - 1) % 3
                    g2[k], m2 = r
                    if pr == k:
                        g2[pr], c = _add(g2[pr], 1)
                    else:
                        g2[pr], c = _add(g_[pr], 1)
                    push(order, n2, g2, pend, m2 + c, 0, ('T', order[i], order[j], order[k]))
            A, C = order[i], order[j]
            if a >= 2 and (A, C) not in pend and (C, A) not in pend:
                # half pair hop of A over C (A is the smaller one: natural order unless they are a returned pair)
                s = g_[i]
                r = _take(g_[j], 2 - s, m)
                if r is not None:
                    restC, m2 = r                       # left-movers after C that are not used
                    o2 = list(order); n2 = list(nu_); g2 = list(g_)
                    n2[i] = (n2[i] + 1) % 3; n2[j] = (n2[j] + 1) % 3
                    # new order: ..., pr, C, A, ...
                    o2[i], o2[j] = C, A
                    n2[i], n2[j] = n2[j], n2[i]
                    c1 = 0
                    if pr != j:
                        g2[pr], c1 = _add(g_[pr], s)
                    g2[i] = 2 - s                      # gap of C
                    g2[j] = restC                      # gap of A
                    if pr == j:
                        g2[j], c1 = _add(g2[j], s)
                    push(o2, n2, g2, pend | {(C, A)}, m2 + c1, 2, ('H', A, C))
            if (A, C) in pend:
                # return: A (the larger, standing first) passes C
                x = g_[i]
                r = _take(g_[j], 2 - x, m)
                if r is not None:
                    rest, m2 = r
                    o2 = list(order); n2 = list(nu_); g2 = list(g_)
                    o2[i], o2[j] = C, A
                    n2[i], n2[j] = n2[j], n2[i]
                    c1 = 0
                    if pr != j:
                        g2[pr], c1 = _add(g_[pr], x)
                    g2[i] = 2 - x
                    g2[j] = rest
                    if pr == j:
                        g2[j], c1 = _add(g2[j], x)
                    push(o2, n2, g2, pend - {(A, C)}, m2 + c1, 0, ('R', A, C))
    return None
