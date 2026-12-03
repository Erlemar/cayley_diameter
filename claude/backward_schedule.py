"""Self-sufficient backward schedule for the abstract right-jump game on a ring of particles.

Input: budgets h_i (deficits) and gaps g_i (sites after particle i).  A covering is x_i in {0,1,2} (passes of i
over its successor) and y_i in {0,1} (pass over the second successor, only if x_i >= 1); the participation
p_i = x_i + y_i + x_(i-1) + y_(i-2) must be congruent to h_i mod 3 and at most h_i.

Schedule: the particles act one after the other, going backwards around the ring from a chosen cut.  When
particle i acts, all particles after it (up to the cut) have acted and the order is the natural one.  It first
hops over triples of sites in its own gap, then performs its passes:
  x_i - 1 full pair hops with i+1 (two sites needed after i+1 each time),
  then, if y_i = 0, a last full pair hop with i+1;
  if y_i = 1: a half hop over i+1, a full pair hop with i+2, and the return of i+1 over i.
No free triple is ever fetched from elsewhere; only the integer gaps count.  Success: all requirements met and
at the end some gap is at least 3.

feasible(h, g) returns (cut, x, y) or None.
"""
import itertools


def allowed(hv):
    return [p for p in range(0, 7) if p <= hv and (p - hv) % 3 == 0]


def simulate(h, g, x, y, cut):
    a = len(h)
    gap = list(g)
    order = [(cut - 1 - k) % a for k in range(a)]        # processing order: cut-1, cut-2, ..., cut
    for i in order:
        nx, n2, pr = (i + 1) % a, (i + 2) % a, (i - 1) % a
        if x[i] == 0:
            continue

        def approach(j, before):
            while gap[j] >= 3:
                gap[j] -= 3
                gap[before] += 3

        approach(i, pr)
        full = x[i] - 1 if y[i] else x[i]
        for _ in range(full):
            approach(i, pr)
            if gap[nx] < 2:
                return False
            gap[nx] -= 2
            gap[pr] += 2
        if y[i]:
            approach(i, pr)
            s = gap[i]
            if gap[nx] < 2 - s:
                return False
            # half hop of i over nx: order becomes pr, nx, i, n2
            gpr = gap[pr] + s
            gnx = 2 - s
            gi = gap[nx] - (2 - s)
            gap[pr], gap[nx], gap[i] = gpr, gnx, gi
            # i approaches n2: its hops put triples into the gap of nx (which now stands before i)
            while gap[i] >= 3:
                gap[i] -= 3
                gap[nx] += 3
            if gap[n2] < 2:
                return False
            gap[n2] -= 2
            gap[nx] += 2
            # return of nx over i: nx first hops over triples (they go to pr)
            while gap[nx] >= 3:
                gap[nx] -= 3
                gap[pr] += 3
            xr = gap[nx]
            if gap[i] < 2 - xr:
                return False
            gpr = gap[pr] + xr
            gi_new = 2 - xr
            gnx_new = gap[i] - (2 - xr)
            gap[pr], gap[i], gap[nx] = gpr, gi_new, gnx_new
        if min(gap) < 0:
            return False
    return max(gap) >= 3


def feasible(h, g):
    a = len(h)
    al = [set(allowed(v)) for v in h]
    XY = [(0, 0), (1, 0), (1, 1), (2, 0), (2, 1)]
    for choice in itertools.product(XY, repeat=a):
        x = [c[0] for c in choice]
        y = [c[1] for c in choice]
        ok = True
        for i in range(a):
            p = x[i] + y[i] + x[(i - 1) % a] + y[(i - 2) % a]
            if p not in al[i]:
                ok = False
                break
        if not ok:
            continue
        for cut in range(a):
            if simulate(h, g, x, y, cut):
                return cut, x, y
    return None
