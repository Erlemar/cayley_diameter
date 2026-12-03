"""Bad offsets with protected cores instead of local defect gadgets (agent G, task 2).

Same corridor normal form as bo_general.py (hops, beta = b mod 3 sweepers per corridor, residues r_k in
{0, beta} delivered by the sweep through p_k), but the global L mod 3 mismatch is left on ONE marked point p_d
(core residue rho = L mod 3; or two points with rho = 1 when L = 2) and removed by Codex's protected-core
circulation (full_goal/binary_front/protected_core.py, multi_core_word): cores (B, C, R) with B, C = 0 mod 3,
R = rho mod 3, B, C >= R + 3 - rho, every other code = 0 mod 3, one shared zero packet; waste 2 sum rho = r(L).

Core at p_d, variant v in {0, 1} (Delta_d = v beta units reach p_d through its own corridor's sweep, so
r_d = rho + v beta in the source).  Pads = the last two R's of corridor d-1's run (never hopped), adjacent to p_d
after the prefix because corridor d-1 is a PRE corridor: its end block holds l_end = beta (v = 0) or 0 (v = 1)
(mod 3) L's, every one of which sweeps the run; for v = 1 the beta sweepers of corridor d continue through p_d and
corridor d-1's run (coverage l_end + beta = beta).  The remaining x = lambda_{d-1} - l_end (mod 3) L's of gap d-1
stand at its start; then nothing passes p_{d-1} (C_{d-1} = 0 mod 3, r_{d-1} = 0).  Hops INTO a pre corridor
with x start L's jump over (L, L, p) (x = 0), (L, p, L) (x = 1) or (p, L, L) (x = 2), so the run stays whole.
Core condition: code(p_d) = rho (mod 3) and Lemma K (ROUTING 11.1; valid at every offset) give
code(p_d) <= b - 1 - l_d - v beta, and l_d >= l_end (the end block lies in p_d's arc), hence
code(p_d) <= pads + rho - 3 with pads = b - l_end - v beta.
"""

import random
import sys

sys.dont_write_bytecode = True
sys.path.insert(
    0, "/home/artgor/cayley/diameter_claude_2026_11_20/agents/G_bad_offset_general"
)
sys.path.insert(
    0, "/home/artgor/cayley/diameter_codex_2026_11_20/full_goal/binary_front"
)
from frozen_bo_general import (
    problem_any,
    positions,
    build_lift,
    fast_finish,
    mirror_config,
    mirror_lift,  # noqa: E402
    mirror_word,
    perm_of,
    r_of_L,
    up,
    q_order_deficit,
    offsets,
    random_derangement,
    SpaceError,
)
from nr_check import apply_move, check_path, ell, D_of, g_of  # noqa: E402
from code_finish import right_code  # noqa: E402
from protected_core import multi_core_word  # noqa: E402


class PlanError(Exception):
    pass


def hop_L(eta, x, k, m):
    """L's of the hop piece at the end of gap k (for the eta_{k+1} R's hopping into corridor k+1)."""
    if eta[(k + 1) % m] == 0:
        return 0
    return (2, 1, 0)[x[(k + 1) % m]]


# ---------------------------------------------------------------- plan


def plan(P, ch, check=True):
    """ch: cores = list of (d, rho, v); pattern = dict cycle index -> list of non-core points with r = beta, or
    None (first ones); phases = list per cycle or None; shift in {0,1,2}."""
    m, tau, h, v, gaps = P["m"], P["tau"], P["h"], P["v"], P["gaps"]
    beta = P["b"] % 3
    assert beta in (1, 2)
    L = P["a"] * P["b"] - P["q"]
    cores = [tuple(c) for c in ch["cores"]]
    assert (
        sum(c[1] for c in cores) == L % 3
    ), "core residues must sum to L mod 3 (waste r(L))"
    core = {d: (rho, var) for d, rho, var in cores}
    assert len(core) == len(cores) and all(
        var in (0, 1) and rho in (1, 2) for _, rho, var in cores
    )
    r = [None] * m
    for d, (rho, var) in core.items():
        r[d] = (rho + var * beta) % 3
    for ci, C in enumerate(P["cycles"]):
        rest = [i for i in C if i not in core]
        s = (sum(h[i] for i in C) - sum(r[i] for i in C if i in core)) % 3
        N = (s * beta) % 3
        pick = ch["pattern"].get(ci) if ch.get("pattern") else None
        if pick is None:
            if N > len(rest):
                raise PlanError("cycle %d cannot carry its sum" % ci)
            pick = rest[:N]
        if len(pick) % 3 != N or not set(pick) <= set(rest):
            raise PlanError("bad pattern for cycle %d" % ci)
        for i in rest:
            r[i] = beta if i in pick else 0
    for C in P["cycles"]:
        assert sum(r[i] for i in C) % 3 == sum(h[i] for i in C) % 3
    z = [None] * m
    for ci, C in enumerate(P["cycles"]):
        s0 = C[0]
        z[s0] = 0 if s0 == 0 else (ch["phases"][ci] if ch.get("phases") else 0)
        j = s0
        while True:
            nxt = tau[j]
            val = (z[j] + r[j] - h[j]) % 3
            if nxt == s0:
                assert val == z[s0]
                break
            z[nxt] = val
            j = nxt
    lam = [(z[k + 1] - z[k]) % 3 for k in range(m - 1)] + [(v - z[m - 1]) % 3]
    # units delivered to p_k by the sweep through it: r_k for ordinary points, v beta for core points
    delta = [(core[k][1] * beta if k in core else r[k]) for k in range(m)]
    T = [0 if delta[k] == 0 else 2 for k in range(m)]
    eta = [None] * (m + 1)
    eta[0] = ch["shift"] % 3
    for k in range(m):
        eta[k + 1] = (eta[k] + gaps[k] - lam[k] - T[k]) % 3
    assert eta[m] == eta[0], "hop closure failed"
    eta = eta[:m]
    kind = ["pre" if (k + 1) % m in core else "normal" for k in range(m)]
    pvar = [core[(k + 1) % m][1] if kind[k] == "pre" else None for k in range(m)]
    x = [0] * m
    for _ in range(5):
        new = [0] * m
        for k in range(m):
            if kind[k] == "pre":
                new[k] = (lam[k] - lend_min(beta, pvar[k], hop_L(eta, x, k, m))) % 3
        if new == x:
            break
        x = new
    else:
        raise PlanError("start-L fixed point did not converge")
    for k in range(m):
        if check and kind[k] == "pre" and x[k] > 0 and delta[k] != 0:
            raise PlanError(
                "pre corridor %d with start L's must not sweep through its point" % k
            )
    for d, (rho, var) in core.items():
        if check and var == 1 and (kind[d] == "pre" or m == 2):
            raise PlanError(
                "variant-1 core point %d whose own corridor is pre (or m = 2)" % d
            )
    return dict(
        beta=beta,
        L=L,
        r=r,
        z=z,
        lam=lam,
        delta=delta,
        T=T,
        eta=eta,
        kind=kind,
        x=x,
        pvar=pvar,
        cores=cores,
        core=core,
    )


def lend_min(beta, var, hl):
    """Least end block of a pre corridor: = beta (v = 0) or 0 (v = 1) mod 3, >= beta (v = 0), >= the hop L's."""
    target = beta if var == 0 else 0
    return up(max(beta if var == 0 else 0, hl), target)


# ---------------------------------------------------------------- arrangement


def bounds(P, pl):
    """lo_k (least L count), cmin_k, cmax_k (run-length interval) for every corridor kind:
    normal: R^c L^l, beta sweepers; pre: L^x R^c L^l_end, all end L's sweep; startpk: L^x R^c L^l_end with
    x = 3 - beta start L's and beta sweepers that stop after them (a zero packet x + beta >= 3).
    """
    m, gaps = P["m"], P["gaps"]
    lam, eta, kind, T, beta, x, pvar = (
        pl["lam"],
        pl["eta"],
        pl["kind"],
        pl["T"],
        pl["beta"],
        pl["x"],
        pl["pvar"],
    )
    lo, cmin, cmax = [None] * m, [None] * m, [None] * m
    for k in range(m):
        e_in, e_out, hl = eta[k], eta[(k + 1) % m], hop_L(eta, x, k, m)
        if kind[k] == "normal":
            lo[k] = up(max(beta, hl), lam[k])
            cmin[k] = up(e_in, T[k])
        elif kind[k] == "startpk":
            lo[k] = up(x[k] + max(beta, hl), lam[k])
            cmin[k] = up(e_in, T[k])
        else:
            lo[k] = x[k] + lend_min(beta, pvar[k], hl)
            assert lo[k] % 3 == lam[k]
            cmin[k] = up(e_in + 2, T[k])  # two non-hopped pads
        cmax[k] = (
            gaps[k] + e_in - e_out - lo[k]
        )  # cells: (start L's) + c + L's + e_out, c = C - e_in
        assert (cmax[k] - T[k]) % 3 == 0
    return lo, cmin, cmax


def zero_blocks(P, pl, counts):
    """Sizes of code-0 L blocks after the prefix, for L counts `counts` (every size is nondecreasing in the
    counts and independent of the run lengths, whose residues are fixed)."""
    m, beta, kind, x, pvar, delta = (
        P["m"],
        pl["beta"],
        pl["kind"],
        pl["x"],
        pl["pvar"],
        pl["delta"],
    )
    core = pl["core"]
    out = []
    for k in range(m):
        nk = (k + 1) % m
        inc = 0  # sweepers of corridor k+1 that pass p_{k+1} and stop right after corridor k's end block
        if kind[nk] == "normal" and delta[nk] and not (nk in core and core[nk][1] == 1):
            inc = beta
        elif kind[nk] == "pre" and x[nk] == 0 and delta[nk]:
            inc = (counts[nk] - x[nk]) + (beta if pvar[nk] == 1 else 0)
        if kind[k] == "normal":
            out.append(counts[k] - beta + inc)  # (C_k = 0 leaves all L's: only larger)
        elif kind[k] == "startpk":
            out.append(x[k] + beta)
            out.append(counts[k] - x[k] - beta + inc)
        else:
            if x[k] > 0:
                out.append(counts[k] + (beta if pvar[k] == 1 else 0))
    return out


def with_packet(P, pl):
    """Return (pl', reserve): pl' possibly converts one normal corridor into a start-L packet corridor at no
    extra L cost; reserve = True if a spare L triple must still be reserved."""
    m, beta, kind, delta, lam, eta, core = (
        P["m"],
        pl["beta"],
        pl["kind"],
        pl["delta"],
        pl["lam"],
        pl["eta"],
        pl["core"],
    )
    lo, _, _ = bounds(P, pl)
    if max(zero_blocks(P, pl, lo) + [0]) >= 3:
        return pl, False
    for k in range(m):
        if kind[k] != "normal" or delta[k] != 0:
            continue
        hl = hop_L(eta, pl["x"], k, m)
        xk = 3 - beta
        if up(xk + max(beta, hl), lam[k]) != lo[k]:
            continue
        x2 = list(pl["x"])
        x2[k] = xk
        kind2 = list(kind)
        kind2[k] = "startpk"
        pl2 = dict(pl, x=x2, kind=kind2)
        lo2, cmin2, cmax2 = bounds(P, pl2)
        if (
            all(lo2[j] <= lo[j] for j in range(m))
            and max(zero_blocks(P, pl2, lo2) + [0]) >= 3
        ):
            return pl2, False
    return pl, True


def arrange(P, pl, rng=None):
    m, gaps, v = P["m"], P["gaps"], P["v"]
    pl, reserve = with_packet(P, pl)
    eta, kind, x, beta, pvar = pl["eta"], pl["kind"], pl["x"], pl["beta"], pl["pvar"]
    lo, cmin, cmax = bounds(P, pl)
    for k in range(m):
        if cmax[k] < cmin[k]:
            raise SpaceError("gap %d (%s) too small" % (k, kind[k]))
    nR = P["n"] - m - v
    cap = list(cmax)
    if reserve:
        cands = [k for k in range(m) if kind[k] == "normal" and cmax[k] - cmin[k] >= 3]
        if not cands:
            raise SpaceError("no room for the packet triple")
        k0 = rng.choice(cands) if rng else cands[0]
        cap[k0] -= 3
    if sum(cmin) > nR:
        raise SpaceError("R supply too small")
    if sum(cap) < nR:
        raise SpaceError("L supply too small")
    C = list(cmin)
    excess = nR - sum(C)
    assert excess % 3 == 0
    order = list(range(m))
    if rng:
        rng.shuffle(order)
    for k in order:
        take = min((cap[k] - C[k]) // 3, excess // 3)
        C[k] += 3 * take
        excess -= 3 * take
    assert excess == 0
    counts = [gaps[k] + eta[k] - eta[(k + 1) % m] - C[k] for k in range(m)]
    assert sum(counts) == v and all(counts[k] >= lo[k] for k in range(m))
    assert max(zero_blocks(P, pl, counts) + [0]) >= 3
    arr = []
    for k in range(m):
        g, l, e_in, e_out = gaps[k], counts[k], eta[k], eta[(k + 1) % m]
        hl = hop_L(eta, x, k, m)
        hop = ("R" * e_out + "L" * hl) if e_out else ""
        c = C[k] - e_in
        if kind[k] == "normal":
            s = "R" * c + "L" * (l - hl) + hop
        elif kind[k] == "startpk":
            le = l - x[k]
            assert le >= max(beta, hl)
            s = "L" * x[k] + "R" * c + "L" * (le - hl) + hop
        else:
            le = l - x[k]
            assert le % 3 == (beta if pvar[k] == 0 else 0) and le >= hl and c >= 2
            s = "L" * x[k] + "R" * c + "L" * (le - hl) + hop
        assert len(s) == g and s.count("L") == l and c >= 0, (k, s, g, l, c)
        arr.append(s)
    pl["counts"], pl["C"] = counts, C
    return counts, C, arr, pl


# ---------------------------------------------------------------- the word


def execute(P, pl, arr):
    m, n, b, gaps = P["m"], P["n"], P["b"], P["gaps"]
    beta, eta, kind, r, x, delta, pvar = (
        pl["beta"],
        pl["eta"],
        pl["kind"],
        pl["r"],
        pl["x"],
        pl["delta"],
        pl["pvar"],
    )
    core = pl["core"]
    pts = positions(gaps)
    w0 = build_lift(P, arr)
    code0 = right_code(w0)
    for k in range(m):
        assert code0[pts[k]] % 3 == r[k] % 3, ("marked residue", k, code0[pts[k]], r[k])
        for i, ch in enumerate(arr[k]):
            assert code0[pts[k] + 1 + i] == (0 if ch == "L" else b), ("bg code", k, i)
    tok = [w0[c] % n for c in range(n)]
    marked_tok = [tok[p] for p in pts]
    hopR, mainR, Lend, Lstart = {}, {}, {}, {}
    for k in range(m):
        s, base = arr[k], pts[k] + 1
        e_out = eta[(k + 1) % m]
        cells_R = [base + i for i, ch in enumerate(s) if ch == "R"]
        cells_L = [base + i for i, ch in enumerate(s) if ch == "L"]
        hopR[(k + 1) % m] = (
            [tok[c] for c in cells_R[len(cells_R) - e_out :]] if e_out else []
        )
        mainR[k] = [
            tok[c] for c in (cells_R[: len(cells_R) - e_out] if e_out else cells_R)
        ]
        Lstart[k] = (
            [tok[c] for c in cells_L[: x[k]]] if kind[k] in ("pre", "startpk") else []
        )
        Lend[k] = [tok[c] for c in cells_L[len(Lstart[k]) :]]
    state = {"w": w0, "W": 0, "word": []}
    pos = {tok[c]: c for c in range(n)}

    def do(i, d, expect=0):
        w2, dl = apply_move(state["w"], i % n, d)
        assert 3 + dl == expect, ("unexpected waste", i, d, 3 + dl, expect)
        state["w"], state["W"] = w2, state["W"] + 3 + dl
        state["word"].append((i % n, d))
        for kk in range(4):
            c = (i + kk) % n
            pos[w2[c] % n] = c

    # 1. ALL hops first.  Into corridor k: over (L, L, p_k), (L, p_k, L) or (p_k, L, L) for x_k = 0, 1, 2.
    for k in range(m):
        for _ in range(eta[k]):
            do(pos[marked_tok[k]] - 3 + x[k], 1)
    run = {k: hopR[k] + mainR[k] for k in range(m)}
    for k in range(m):  # normal form: p_k, start L's (pre), run, end block
        c0 = pos[marked_tok[k]]
        for j, t in enumerate(Lstart[k] + run[k] + Lend[k]):
            assert pos[t] == (c0 + 1 + j) % n, ("normal form", k, j, kind[k])

    def sweep(tokens, span):
        assert span % 3 == 0, span
        for t in tokens:
            for _ in range(span // 3):
                do(pos[t] - 3, -1)

    def pre_span(
        k,
    ):  # the run of pre corridor k, and p_k when nothing blocks and p_k receives
        return len(run[k]) + (1 if (x[k] == 0 and delta[k]) else 0)

    # 2a. pre corridors first: their end blocks sweep their run
    for k in range(m):
        if kind[k] == "pre" and run[k]:
            assert len(run[k]) % 3 == pl["T"][k] and len(Lend[k]) % 3 == (
                beta if pvar[k] == 0 else 0
            )
            sweep(Lend[k], pre_span(k))
    # 2b. normal corridors: beta sweepers; a variant-1 core point's sweepers continue through corridor k-1's run
    for k in range(m):
        if kind[k] != "normal" and k not in core:
            pass
        if kind[k] == "startpk":
            Ck = len(run[k])
            assert Ck % 3 == 0 and delta[k] == 0
            if Ck:
                sweep(Lend[k][:beta], Ck)
            continue
        if kind[k] == "normal":
            Ck = len(run[k])
            if Ck == 0:
                assert pl["T"][k] == 0 and delta[k] == 0
                continue
            assert Ck % 3 == pl["T"][k]
            span = Ck + (1 if delta[k] else 0)
            if k in core and core[k][1] == 1:
                span += pre_span((k - 1) % m)
            sweep(Lend[k][:beta], span)
        elif (
            k in core and core[k][1] == 1
        ):  # pre corridor that is itself a variant-1 core point
            raise PlanError(
                "a variant-1 core point whose own corridor is pre is not supported"
            )
    w1 = state["w"]
    code1 = right_code(w1)
    core_starts = []
    for d, rho, var in pl["cores"]:
        cp = pos[marked_tok[d]]
        pads = run[(d - 1) % m][-2:]
        assert [pos[t] for t in pads] == [
            (cp - 2) % n,
            (cp - 1) % n,
        ], "pads not adjacent to the core point"
        B, Cc, R = code1[(cp - 2) % n], code1[(cp - 1) % n], code1[cp]
        assert (
            B % 3 == 0 and Cc % 3 == 0 and R % 3 == rho and min(B, Cc) >= R + 3 - rho
        ), ("core cond", B, Cc, R)
        core_starts.append((cp - 2) % n)
    cells = {(s + i) % n for s in core_starts for i in range(3)}
    assert all(
        code1[i] % 3 == 0 for i in range(n) if i not in cells
    ), "residue failure after the prefix"
    packets = [
        i
        for i in range(n)
        if all(code1[(i + j) % n] == 0 and (i + j) % n not in cells for j in range(3))
    ]
    if not packets:
        raise SpaceError("no zero triple after the prefix")
    if core_starts:
        res = multi_core_word(w1, core_starts, packets[0])
        tail, W = res["path"], state["W"] + res["waste"]
    else:
        tail, W = fast_finish(w1), state["W"]
    return w0, state["word"] + tail, W, len(state["word"])


# ---------------------------------------------------------------- choices and certification


def core_options(P, L3):
    """One core of residue L mod 3 at any point, either variant; for L = 2 also two residue-1 cores."""
    m = P["m"]
    if L3 == 0:
        return [[]]
    out = [[(d, L3, var)] for d in range(m) for var in (0, 1)]
    if L3 == 2:
        out += [
            [(d, 1, u), (e, 1, w)]
            for d in range(m)
            for e in range(d + 1, m)
            for u in (0, 1)
            for w in (0, 1)
        ]
    return out


def random_pattern(P, cores, rng):
    beta = P["b"] % 3
    core = {d: (rho, var) for d, rho, var in cores}
    pat = {}
    for ci, C in enumerate(P["cycles"]):
        rest = [i for i in C if i not in core]
        s = (
            sum(P["h"][i] for i in C)
            - sum((core[i][0] + core[i][1] * beta) for i in C if i in core)
        ) % 3
        N = (s * beta) % 3
        choices = [k for k in (N, N + 3, N + 6) if k <= len(rest)]
        if not choices:
            return None
        pat[ci] = rng.sample(rest, rng.choice(choices))
    return pat


def rule8_choice(P):
    """The explicit choice of the G0 = 8 counting proof (Lemma S8): one core (rho = L mod 3) at the first
    interface d (cycle(d-1) != cycle(d)) when tau has >= 2 cycles, else at d = 0; variant 0 if C(d) can carry the
    rest of its sum (avoiding d-1 when tau is one cycle), else variant 1; pattern of C(d-1) avoids d-1 when
    possible; the free phase at the interface makes x_{d-1} = 0 when r_{d-1} != 0; shift with eta_d = 0.
    """
    m, beta, h = P["m"], P["b"] % 3, P["h"]
    L3 = (P["a"] * P["b"] - P["q"]) % 3
    cycles = P["cycles"]
    cyc = {i: ci for ci, C in enumerate(cycles) for i in C}
    if L3 == 0:
        return dict(cores=[], pattern=None, phases=None, shift=0)
    if len(cycles) >= 2:
        d = min(i for i in range(m) if cyc[(i - 1) % m] != cyc[i])
    else:
        d = 0
    e = (d - 1) % m
    pattern = {}
    chosen = None
    for var in (0, 1):
        rd = (L3 + var * beta) % 3
        Cd = cycles[cyc[d]]
        rest = [i for i in Cd if i != d]
        N = ((sum(h[i] for i in Cd) - rd) * beta) % 3
        avail = [i for i in rest if i != e]
        if N <= len(avail):
            chosen, pattern[cyc[d]] = var, avail[:N]
            break
        if N <= len(rest) and len(cycles) >= 2:
            chosen, pattern[cyc[d]] = var, rest[:N]
            break
    if chosen is None:
        return None
    if cyc[e] != cyc[d]:
        Ce = cycles[cyc[e]]
        N = (sum(h[i] for i in Ce) * beta) % 3
        others = [i for i in Ce if i != e]
        pattern[cyc[e]] = others[:N] if N <= len(others) else Ce[:N]
    ch = dict(
        cores=[(d, L3, chosen)], pattern=pattern, phases=[0] * len(cycles), shift=0
    )
    pl = plan(P, ch, check=False)
    if len(cycles) >= 2 and pl["r"][e] != 0:
        target = beta if chosen == 0 else 0  # l_end with eta_d = 0
        free = cyc[d] if cycles[cyc[d]][0] != 0 else cyc[e]
        for t in range(3):
            ph = [0] * len(cycles)
            ph[free] = t
            pl = plan(P, dict(ch, phases=ph), check=False)
            if pl["lam"][e] % 3 == target:
                ch["phases"] = ph
                break
    pl = plan(P, ch, check=False)
    ch["shift"] = (-pl["eta"][d]) % 3
    return ch


def candidates(P, rng, tries, mode):
    L3 = (P["a"] * P["b"] - P["q"]) % 3
    if mode == "rule8":
        try:
            ch = rule8_choice(P)
        except PlanError:
            ch = None
        return [ch] if ch is not None else []
    opts = core_options(P, L3)
    base = [
        dict(cores=cs, pattern=None, phases=None, shift=s)
        for cs in opts
        for s in range(3)
    ]
    rnd = []
    if mode in ("search", "random", "fast"):
        for _ in range(tries):
            rnd.append(
                dict(
                    cores=rng.choice(opts),
                    pattern="random",
                    phases=[rng.randrange(3) for _ in P["cycles"]],
                    shift=rng.randrange(3),
                )
            )
    if mode == "rule":
        return base
    if (
        mode == "fast"
    ):  # rule8, then single-core scan, then random choices; the full scan only for small m
        try:
            first = [rule8_choice(P)]
        except PlanError:
            first = []
        single = [c for c in base if len(c["cores"]) <= 1]
        rest = [c for c in base if len(c["cores"]) > 1] if P["m"] <= 10 else []
        return [c for c in first if c is not None] + single + rnd + rest
    return rnd + base if mode == "random" else base + rnd


def try_picture(tau, b, gaps, rng, tries, mode):
    P = problem_any(tau, b, gaps)
    last = None
    for ch in candidates(P, rng, tries, mode):
        ch = dict(ch)
        if ch.get("pattern") == "random":
            ch["pattern"] = random_pattern(P, ch["cores"], rng)
            if ch["pattern"] is None:
                continue
        try:
            pl = plan(P, ch)
            counts, C, arr, pl = arrange(
                P, pl, rng if mode in ("search", "random") else None
            )
        except (PlanError, SpaceError) as ex:
            last = ex
            continue
        return P, pl, counts, C, arr, ch
    raise SpaceError(str(last))


def certify(tau, b, gaps, rng=None, picture="auto", mode="rule", tries=60):
    tau, gaps = tuple(tau), tuple(gaps)
    m, n = len(tau), len(tau) + sum(gaps)
    a = n - b
    P0 = problem_any(tau, b, gaps)
    L = a * b - P0["q"]
    pics = []
    if picture in ("direct", "auto") and b % 3:
        pics.append("direct")
    if picture in ("mirror", "auto") and a % 3:
        pics.append("mirror")
    if picture == "auto" and len(pics) == 2 and (a - P0["D"]) > (b - P0["A"]):
        pics.reverse()
    err = None
    for pic in pics:
        try:
            if pic == "direct":
                P, pl, counts, C, arr, ch = try_picture(tau, b, gaps, rng, tries, mode)
                w0, word, W, npre = execute(P, pl, arr)
            else:
                t2, g2 = mirror_config(tau, gaps)
                P, pl, counts, C, arr, ch = try_picture(t2, a, g2, rng, tries, mode)
                w2, word2, W, npre = execute(P, pl, arr)
                w0, word = mirror_lift(w2), mirror_word(word2, n)
        except (SpaceError, PlanError) as ex:
            err = ex
            continue
        break
    else:
        return {"status": "space", "msg": str(err), "n": n, "b": b, "m": m}
    assert q_order_deficit(tau) == P0["q"]
    p = perm_of(tau, b, gaps)
    assert all(w0[c] % n == p[c] for c in range(n)), "lift is not a lift of rho_b sigma"
    disp = [w0[c] - c for c in range(n)]
    assert sum(disp) == 0 and max(disp) - min(disp) <= n
    assert ell(w0) == L, ("lift length", ell(w0), L)
    assert check_path(w0, word), "word does not sort the lift"
    assert 3 * len(word) == L + W
    assert W == r_of_L(L) == 2 * (L % 3), (W, r_of_L(L))
    assert len(word) == g_of(L) <= D_of(n)
    return {
        "status": "ok",
        "n": n,
        "b": b,
        "a": a,
        "m": m,
        "q": P0["q"],
        "L": L,
        "W": W,
        "moves": len(word),
        "D": D_of(n),
        "B": 3 * D_of(n) - L,
        "picture": pic,
        "beta": pl["beta"],
        "ncyc": len(P0["cycles"]),
        "cores": pl["cores"],
        "kinds": sorted(set(pl["kind"])),
        "x": [pl["x"][k] for k in range(m) if pl["kind"][k] == "pre"],
        "shift": ch["shift"],
        "rule": ch.get("pattern") is None and ch.get("phases") is None,
        "word": word,
        "lift": w0,
    }


if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    G0 = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    trials = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    mode = sys.argv[4] if len(sys.argv) > 4 else "rule"
    okind = sys.argv[5] if len(sys.argv) > 5 else "bad"
    stat = {}
    for _ in range(trials):
        m = rng.randint(2, 9)
        tau = random_derangement(m, rng)
        gaps = [G0 if rng.random() < 0.5 else rng.randint(G0, G0 + 3) for _ in range(m)]
        n = m + sum(gaps)
        bs = offsets(n, okind)
        if not bs:
            continue
        b = rng.choice(bs)
        res = certify(tau, b, gaps, rng, mode=mode)
        key = (res["status"], res.get("beta"), res.get("msg"))
        stat[key] = stat.get(key, 0) + 1
    print(stat)
