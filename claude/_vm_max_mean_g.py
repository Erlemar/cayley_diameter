"""Least and largest mean number of left-movers for a right-mover (mean of g) over the closed walks of a list of
windows.  A window of L letters is an edge from its first L-1 letters to its last L-1 letters with the weight g of
its last letter.  Howard's policy iteration, exact for the cycle means (fractions are compared with a tolerance far
below 1/(number of states)^2).
usage: max_mean_g.py windows.txt"""
import sys
import numpy as np
wins = [l.strip() for l in open(sys.argv[1], encoding="utf-8") if l.strip()]
ids = {}
def nid(s):
    v = ids.get(s)
    if v is None:
        v = len(ids); ids[s] = v
    return v
eu = np.empty(len(wins), dtype=np.int64); ev = np.empty(len(wins), dtype=np.int64); ew = np.empty(len(wins), dtype=np.float64)
for i, w in enumerate(wins):
    eu[i] = nid(w[:-1]); ev[i] = nid(w[1:]); ew[i] = int(w[-1]) % 3
n = len(ids)
# keep only the states with an outgoing and an incoming edge, repeatedly
alive = np.ones(n, dtype=bool)
while True:
    ok = alive[eu] & alive[ev]
    outd = np.bincount(eu[ok], minlength=n); ind = np.bincount(ev[ok], minlength=n)
    na = alive & (outd > 0) & (ind > 0)
    if na.sum() == alive.sum(): break
    alive = na
ok = alive[eu] & alive[ev]; eu = eu[ok]; ev = ev[ok]; ew = ew[ok]
print("windows on closed walks: %d, states %d" % (len(eu), int(alive.sum())))
def howard(sign):
    w = ew * sign
    m = len(eu)
    order = np.lexsort((-w, eu))                      # first edge of every node: the heaviest
    first = np.full(n, -1, dtype=np.int64)
    uu = eu[order]; firstpos = np.r_[0, np.flatnonzero(np.diff(uu)) + 1]
    first[uu[firstpos]] = order[firstpos]
    pol = first.copy()                                # edge index chosen by every alive node
    nodes = np.flatnonzero(alive)
    eta = np.zeros(n); x = np.zeros(n)
    for it in range(1000):
        # value determination on the policy graph
        nxt = np.full(n, -1, dtype=np.int64); nxt[nodes] = ev[pol[nodes]]
        wp = np.zeros(n); wp[nodes] = w[pol[nodes]]
        state = np.zeros(n, dtype=np.int8)            # 0 new, 1 on stack, 2 done
        for s in nodes:
            if state[s]: continue
            path = []; u = s
            while state[u] == 0:
                state[u] = 1; path.append(u); u = nxt[u]
            if state[u] == 1:                         # new cycle through u
                k = path.index(u); cyc = path[k:]
                e = sum(wp[c] for c in cyc) / len(cyc)
                eta[u] = e; x[u] = 0.0
                for c in reversed(cyc[1:]):
                    eta[c] = e; x[c] = wp[c] - e + x[nxt[c]]
                tail = path[:k]
            else:
                tail = path
            for c in reversed(tail):
                eta[c] = eta[nxt[c]]; x[c] = wp[c] - eta[c] + x[nxt[c]]
            for c in path: state[c] = 2
        # improvement
        better_eta = eta[ev] > eta[eu] + 1e-11
        changed = False
        if better_eta.any():
            idx = np.flatnonzero(better_eta)
            best = {}
            for i in idx:
                u = eu[i]
                if u not in best or eta[ev[i]] > eta[ev[best[u]]]: best[u] = i
            for u, i in best.items(): pol[u] = i
            changed = True
        else:
            gain = w - eta[ev] + x[ev] - x[eu]
            cand = np.flatnonzero((np.abs(eta[ev] - eta[eu]) <= 1e-11) & (gain > 1e-9))
            if len(cand):
                best = {}
                for i in cand:
                    u = eu[i]
                    if u not in best or gain[i] > gain[best[u]]: best[u] = i
                for u, i in best.items(): pol[u] = i
                changed = True
        if not changed: break
    return eta[nodes].max() * sign if sign > 0 else -(eta[nodes].max())
if len(eu):
    hi = howard(1.0); lo = howard(-1.0)
    print("mean number of left-movers for a right-mover on closed walks: between %.4f and %.4f" % (lo, hi))
