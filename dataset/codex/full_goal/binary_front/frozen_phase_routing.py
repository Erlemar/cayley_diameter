"""Frozen mathematical helper functions, copied verbatim from reviewed sources.

Origin and exact hashes are recorded in frozen_routing_manifest.json.
This module contains no CLI operations.
"""



def cycle_index(d):
    owner = {}
    for c, blk in enumerate(d["blocks"]):
        for i in blk:
            owner[i] = c
    return owner


def demands(d):
    h = d["constants"]
    return [sum(h[i] for i in blk) % 3 for blk in d["blocks"]]


def plan_residues(d, chosen):
    """Assign block values s_B and sink residues: returns (r, sinks) or None."""
    m = d["m"]
    owner = cycle_index(d)
    k = len(d["blocks"])
    dem = demands(d)
    inblock = set()
    for x in chosen:
        inblock |= {x, (x + 1) % m}
    # forest adjacency on cycles
    adj = {c: [] for c in range(k)}
    for x in chosen:
        a, b = owner[x], owner[(x + 1) % m]
        adj[a].append((b, x))
        adj[b].append((a, x))
    seen = set()
    r = [0] * m
    sinks = {}
    for root in range(k):
        if root in seen:
            continue
        # collect component (BFS order)
        order, parent = [root], {root: (None, None)}
        seen.add(root)
        qi = 0
        while qi < len(order):
            c = order[qi]
            qi += 1
            for nb, x in adj[c]:
                if nb not in seen:
                    seen.add(nb)
                    parent[nb] = (c, x)
                    order.append(nb)
        D = sum(dem[c] for c in order) % 3
        need = {c: dem[c] for c in order}
        if D:
            # sink at a singleton point of some cycle in the component
            cand = [p for c in order for p in d["blocks"][c] if p not in inblock]
            if not cand:
                return None
            p = cand[0]
            sinks[p] = D
            r[p] = D
            need[owner[p]] = (need[owner[p]] - D) % 3
        # leaf elimination: process in reverse BFS order, push requirement to parent through the block
        for c in reversed(order):
            par, x = parent[c]
            if par is None:
                assert need[c] % 3 == 0
                continue
            # block (x, x+1): residues s at x, -s at x+1; c contributes the endpoint that lies in c
            if owner[x] == c:
                s = need[c] % 3
                r[x] = (r[x] + s) % 3
                r[(x + 1) % m] = (r[(x + 1) % m] - s) % 3
                need[par] = (need[par] + s) % 3
            else:
                s = (-need[c]) % 3  # c owns x+1 with residue -s = need
                r[x] = (r[x] + s) % 3
                r[(x + 1) % m] = (r[(x + 1) % m] - s) % 3
                need[par] = (need[par] - s) % 3
            need[c] = 0
    # check cycle sums
    h = d["constants"]
    for blk in d["blocks"]:
        assert sum(r[i] for i in blk) % 3 == sum(h[i] for i in blk) % 3
    return r, sinks


def solve_z(d, r, chosen):
    """z with residues r (cycle phases chosen to meet the block constraints z_y - z_x = r_x)."""
    m, tau, h, v = d["m"], d["tau"], d["constants"], d["v"]
    owner = cycle_index(d)
    k = len(d["blocks"])
    base = [None] * m
    for blk in d["blocks"]:
        s0 = blk[0]
        base[s0] = 0
        j = s0
        while True:
            nxt = tau[j]
            val = (base[j] + r[j] - h[j]) % 3
            if nxt == s0:
                assert val == 0
                break
            base[nxt] = val
            j = nxt
    phi = [None] * k
    adj = {c: [] for c in range(k)}
    for x in chosen:
        a, b = owner[x], owner[(x + 1) % m]
        adj[a].append((b, x))
        adj[b].append((a, x))

    def zval(i):
        return (base[i] + phi[owner[i]]) % 3

    def bsucc(x):  # base part of z_{x+1}; z_m = z_0 + v
        return (base[(x + 1) % m] + (v if x == m - 1 else 0)) % 3

    def zsucc(x):
        return (bsucc(x) + phi[owner[(x + 1) % m]]) % 3

    # constraint per block x: (bsucc(x) + phi[owner[x+1]]) - (base[x] + phi[owner[x]]) = r[x]
    order_roots = [owner[0]] + [c for c in range(k) if c != owner[0]]
    for root in order_roots:
        if phi[root] is not None:
            continue
        phi[root] = (-base[0]) % 3 if root == owner[0] else 0
        stack = [root]
        while stack:
            c = stack.pop()
            for nb, x in adj[c]:
                if phi[nb] is not None:
                    continue
                if owner[x] == c:  # nb owns x+1
                    phi[nb] = (r[x] + base[x] + phi[c] - bsucc(x)) % 3
                else:  # nb owns x
                    phi[nb] = (bsucc(x) + phi[c] - r[x] - base[x]) % 3
                stack.append(nb)
    z = [zval(i) for i in range(m)]
    if z[0] != 0:
        return None
    for x in chosen:
        if (zsucc(x) - z[x]) % 3 != r[x] % 3:
            return None
    return z
