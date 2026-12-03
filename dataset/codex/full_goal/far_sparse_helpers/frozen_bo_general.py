"""Bad offsets, general sparse sigma (agent G): corridor normal form + sweeps + waste-2 defects.

p = rho_b sigma, 3 !| b (the construction itself never uses a mod 3); marked points p_0 < ... < p_{m-1}
(p_0 = 0), gap k = the g_k background cells after p_k; tau = ordinal permutation of the marked points (a
derangement).  Ordinary lift: marked label sigma(c) + b - n[sigma(c) > c], R background c + b, L background
c + b - n, v = b - A L backgrounds.  beta = b mod 3 in {1, 2} (in the chosen picture: direct, or mirrored, where
the offset is a).

Construction (all residues mod 3), choices ch = (pattern, phases, defects, shift):
  1. residues r_k in {0, beta} with the cycle sums sum_{i in C} r_i = sum_{i in C} h_i (N_C = beta * sigma_C
     points of C get beta); z from r (CHARGES Lemma 2: r_i = h_i + z_tau(i) - z_i), lambda_k = L-count of gap k.
  2. #defects = L mod 3 (L = ab - q); targets T_k = run length mod 3 of corridor k:
     normal: beta = 1: 2 r_k, beta = 2: r_k; beta = 1 defect (Codex residue-one gadget): r = 0 -> 1 (type I),
     r = 1 -> 0 (type II); beta = 2 defect (Codex pair rule on the last two R's, type P): r + 2.
  3. hops eta_k in {0,1,2}: eta_{k+1} = eta_k + g_k - lambda_k - T_k (closes iff #defects = L mod 3); eta_0 = shift.
  4. arrangement: gap k = R^c L^(l-2) R^eta_{k+1} L L (eta_{k+1} > 0) or R^c L^l; defect I/II: R^c T R L^... .
  5. word: hops, pair rules, sweeps (beta leftmost L's of each corridor pass the run, and p_k iff the run is
     2 mod 3; defect I/II: T passes the run before the carrier, and p_d for type II), residue-one gadgets,
     then the zero-packet finisher.  Waste = 2 * #defects = r(L).
Every word is replayed with check_path on the ORIGINAL instance's lift; ell = ab - q, W = r(L), |word| = g(L)
<= D(n) are asserted.
"""

import itertools
import random
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, "/home/artgor/cayley/theory/diameter/band")
sys.path.insert(0, "/home/artgor/cayley/theory/diameter/exact_upper_codex")
from nr_check import apply_move, check_path, ell, D_of, g_of  # noqa: E402
from code_finish import right_code  # noqa: E402


class SpaceError(Exception):
    pass


def positions(gaps):
    out, at = [], 0
    for g in gaps:
        out.append(at)
        at += g + 1
    return out


def cycles_of(tau):
    seen, out = set(), []
    for s in range(len(tau)):
        if s in seen:
            continue
        blk, j = [], s
        while j not in seen:
            seen.add(j)
            blk.append(j)
            j = tau[j]
        assert j == s
        out.append(blk)
    return out


def problem_any(tau, b, gaps):
    """Codex's residue_capacity.problem without the 3 | b restriction (e, A, D, q depend on tau only)."""
    tau, gaps = tuple(tau), tuple(gaps)
    m = len(tau)
    assert (
        m >= 2 and sorted(tau) == list(range(m)) and all(tau[i] != i for i in range(m))
    )
    n = m + sum(gaps)
    A = sum(tau[i] > i for i in range(m))
    D = m - A
    marked = tuple(tau[i] + A - m * int(tau[i] > i) for i in range(m))
    e = right_code(marked)
    q = A * D - sum(e)
    v = b - A
    h = [e[i] + v * int(tau[i] < i) for i in range(m)]
    cyc = cycles_of(tau)
    charges = [b * sum(tau[i] < i for i in C) - sum(h[i] for i in C) for C in cyc]
    assert sum(charges) == q
    return dict(
        tau=tau,
        gaps=gaps,
        m=m,
        n=n,
        a=n - b,
        b=b,
        A=A,
        D=D,
        q=q,
        v=v,
        h=h,
        cycles=cyc,
        charges=charges,
    )


def q_order_deficit(tau):
    """ORDER_DEFICIT.md: q = A D - E, E = sum_{i<j} |[tau(i)>i] - [tau(j)>j] - [tau(j)<tau(i)]| (independent of
    Codex's right_code computation used in problem_any)."""
    m = len(tau)
    A = sum(tau[i] > i for i in range(m))
    E = sum(
        abs(int(tau[i] > i) - int(tau[j] > j) - int(tau[j] < tau[i]))
        for i in range(m)
        for j in range(i + 1, m)
    )
    return A * (m - A) - E


def perm_of(tau, b, gaps):
    """p[c] = target cell of the token in cell c, for p = rho_b sigma."""
    m, n = len(tau), len(tau) + sum(gaps)
    pts = positions(gaps)
    sig = list(range(n))
    for k in range(m):
        sig[pts[k]] = pts[tau[k]]
    return [(sig[c] + b) % n for c in range(n)]


def build_lift(P, arr):
    tau, b, gaps, n, m = P["tau"], P["b"], P["gaps"], P["n"], P["m"]
    pts = positions(gaps)
    w = [None] * n
    for k in range(m):
        c, t = pts[k], pts[tau[k]]
        w[c] = t + b - n * int(t > c)
        assert len(arr[k]) == gaps[k]
        for i, ch in enumerate(arr[k]):
            cc = c + 1 + i
            w[cc] = cc + b - n * int(ch == "L")
    w = tuple(w)
    assert sum(w[c] - c for c in range(n)) == 0
    disp = [w[c] - c for c in range(n)]
    assert max(disp) - min(disp) <= n
    assert sum(s.count("L") for s in arr) == P["v"]
    return w


def r_of_L(L):
    return 3 * g_of(L) - L


def fast_finish(w):
    """Zero-packet finisher (CODE_FINISH) with incremental code updates; caller replays the word."""
    n = len(w)
    code = right_code(w)
    if any(c % 3 for c in code):
        return None
    if sum(code) == 0:
        return []
    starts = [
        i
        for i in range(n)
        if code[i] == 0 and code[(i + 1) % n] == 0 and code[(i + 2) % n] == 0
    ]
    if not starts:
        return None
    start = starts[0]
    word = []
    remaining = sum(code)
    while remaining:
        pred = (start - 1) % n
        if code[pred] == 0:
            start = pred
            continue
        assert code[pred] >= 3
        w, dl = apply_move(w, pred, 1)
        assert dl == -3, "packet jump not perfect"
        c = code[pred]
        code[pred] = code[start] = code[(start + 1) % n] = 0
        code[(start + 2) % n] = c - 3
        word.append((pred, 1))
        start = pred
        remaining -= 3
    return word


def up(x, res):
    """Least integer >= x in the residue class res (mod 3)."""
    return x + ((res - x) % 3)


def down(x, res):
    return x - ((x - res) % 3)


# ---------------------------------------------------------------- plan (residues, z, defects, targets, hops)


def residue_counts(P, beta):
    h = P["h"]
    return [(sum(h[i] for i in C) % 3) * beta % 3 for C in P["cycles"]]


def plan(P, ch):
    """ch: dict(pattern = list of point lists (one per cycle, |.| = N_C) or None, phases = list per cycle or None,
    defects = list of corridors (length L mod 3), shift in {0,1,2})."""
    m, tau, h, v, gaps = P["m"], P["tau"], P["h"], P["v"], P["gaps"]
    beta = P["b"] % 3
    assert beta in (1, 2)
    L = P["a"] * P["b"] - P["q"]
    Ns = residue_counts(P, beta)
    r = [0] * m
    for ci, C in enumerate(P["cycles"]):
        pick = ch["pattern"][ci] if ch.get("pattern") else C[: Ns[ci]]
        assert len(pick) == Ns[ci] and set(pick) <= set(C)
        for i in pick:
            r[i] = beta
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
    assert z[0] == 0
    lam = [(z[k + 1] - z[k]) % 3 for k in range(m - 1)] + [(v - z[m - 1]) % 3]
    ndef = L % 3
    defects = list(ch["defects"])
    assert len(defects) == ndef and len(set(defects)) == ndef
    T, kind = [None] * m, ["normal"] * m
    for k in range(m):
        if k in defects:
            if beta == 1:
                kind[k] = "I" if r[k] == 0 else "II"
                T[k] = 1 if r[k] == 0 else 0
            else:
                kind[k] = "P"
                T[k] = (r[k] + 2) % 3
        else:
            T[k] = (2 * r[k]) % 3 if beta == 1 else r[k]
    eta = [None] * (m + 1)
    eta[0] = ch["shift"] % 3
    for k in range(m):
        eta[k + 1] = (eta[k] + gaps[k] - lam[k] - T[k]) % 3
    assert eta[m] == eta[0], "hop closure failed (defect count)"
    return dict(
        beta=beta, L=L, r=r, z=z, lam=lam, defects=defects, T=T, kind=kind, eta=eta[:m]
    )


# ---------------------------------------------------------------- arrangement (L counts, strings)


def bounds(P, pl):
    """Per corridor: (lo, cmin) = least L count and least run length (both in their residue classes), and the
    feasibility interval of the run length C_k: [cmin_k, g_k + eta_k - eta_{k+1} - lo_k].
    """
    m, gaps = P["m"], P["gaps"]
    lam, eta, kind, T, beta = pl["lam"], pl["eta"], pl["kind"], pl["T"], pl["beta"]
    lo, cmin, cmax = [None] * m, [None] * m, [None] * m
    for k in range(m):
        e_in, e_out = eta[k], eta[(k + 1) % m]
        if kind[k] == "normal":
            lo[k] = up(max(beta, 2 if e_out else 0), lam[k])
            cmin[k] = up(e_in, T[k])
        elif kind[k] == "P":
            lo[k] = up(2, lam[k])
            cmin[k] = up(max(e_in, 2), T[k])
        else:  # I / II: run r includes the carrier; r >= e_in + 1 (c >= 0), r >= 4 (I) / 3 (II); l - 1 >= 4
            lo[k] = up(5, lam[k])
            cmin[k] = up(max(e_in + 1, 4 if kind[k] == "I" else 3), T[k])
        cmax[k] = gaps[k] + e_in - e_out - lo[k]
        assert (cmax[k] - T[k]) % 3 == 0
    return lo, cmin, cmax


def end_blocks(P, pl, counts, C):
    """Number of consecutive code-0 L's at the end of each corridor after the prefix (zero-triple test)."""
    m, beta, kind = P["m"], pl["beta"], pl["kind"]
    out = []
    for k in range(m):
        nk = (k + 1) % m
        if kind[k] == "normal":
            rem = counts[k] - (beta if C[k] > 0 else 0)
        elif kind[k] == "P":
            rem = counts[k] - 2
        else:
            rem = counts[k] - 1  # (the gadget makes its own zero triple anyway)
        inc = 0
        if kind[nk] == "normal" and C[nk] % 3 == 2:
            inc = beta
        elif kind[nk] == "P" and C[nk] > 2 and (C[nk] - 2) % 3 == 2:
            inc = 2
        elif kind[nk] == "II":
            inc = 1
        out.append(rem + inc)
    return out


def arrange(P, pl, rng=None):
    """Choose run lengths C_k (equivalently L counts) and build the strings; SpaceError if impossible."""
    m, gaps, v = P["m"], P["gaps"], P["v"]
    eta, kind = pl["eta"], pl["kind"]
    lo, cmin, cmax = bounds(P, pl)
    for k in range(m):
        if cmax[k] < cmin[k]:
            raise SpaceError("gap %d (%s) too small" % (k, kind[k]))
    nR = P["n"] - m - v  # = a - D: the run lengths must sum to this
    cap = list(cmax)
    packet = None
    if not any(kd in ("I", "II") for kd in kind):
        # the proof's packet rule: reserve one extra L triple in a corridor with room (normal first, then P)
        cands = [k for k in range(m) if kind[k] == "normal" and cmax[k] - cmin[k] >= 3]
        cands += [k for k in range(m) if kind[k] == "P" and cmax[k] - cmin[k] >= 3]
        if not cands:
            raise SpaceError("no room for the packet triple")
        packet = rng.choice(cands) if rng else cands[0]
        cap[packet] -= 3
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
    if packet is not None:
        assert end_blocks(P, pl, counts, C)[packet] >= 3
    arr = []
    for k in range(m):
        g, l, e_out = gaps[k], counts[k], eta[(k + 1) % m]
        hop = ("R" * e_out + "LL") if e_out else ""
        if kind[k] in ("normal", "P"):
            c = g - l - e_out
            s = "R" * c + "L" * (l - 2 * bool(e_out)) + hop
        else:
            c = g - l - 1 - e_out
            s = "R" * c + "L" + "R" + "L" * (l - 1 - 2 * bool(e_out)) + hop
        assert len(s) == g and s.count("L") == l and c >= 0
        arr.append(s)
    return counts, C, arr


# ---------------------------------------------------------------- the word


def execute(P, pl, arr):
    """Build the lift and the full word; returns (w0, word, W)."""
    m, n, b, gaps = P["m"], P["n"], P["b"], P["gaps"]
    beta, eta, kind, r = pl["beta"], pl["eta"], pl["kind"], pl["r"]
    pts = positions(gaps)
    w0 = build_lift(P, arr)
    code0 = right_code(w0)
    for k in range(m):
        assert code0[pts[k]] % 3 == r[k], ("marked residue", k, code0[pts[k]], r[k])
        for i, ch in enumerate(arr[k]):
            assert code0[pts[k] + 1 + i] == (0 if ch == "L" else b), ("bg code", k, i)
    assert sum(code0) == P["a"] * b - P["q"]
    tok = [w0[c] % n for c in range(n)]
    marked_tok = [tok[p] for p in pts]
    hopR, mainR, Lblock, Ttok = {}, {}, {}, {}
    for k in range(m):
        s, base = arr[k], pts[k] + 1
        e_out = eta[(k + 1) % m]
        cells_R = [base + i for i, ch in enumerate(s) if ch == "R"]
        cells_L = [base + i for i, ch in enumerate(s) if ch == "L"]
        hopR[(k + 1) % m] = (
            [tok[c] for c in cells_R[len(cells_R) - e_out :]] if e_out else []
        )
        body_R = cells_R[: len(cells_R) - e_out] if e_out else cells_R
        if kind[k] in ("I", "II"):
            Ttok[k] = tok[cells_L[0]]
            cells_L = cells_L[1:]
        mainR[k] = [tok[c] for c in body_R]
        Lblock[k] = [tok[c] for c in cells_L]
    state = {"w": w0, "W": 0, "word": []}
    pos = {tok[c]: c for c in range(n)}

    def do(i, d, expect=0):
        w2, dl = apply_move(state["w"], i % n, d)
        assert 3 + dl == expect, ("unexpected waste", i, d, 3 + dl, expect)
        state["w"], state["W"] = w2, state["W"] + 3 + dl
        state["word"].append((i % n, d))
        for k in range(4):
            c = (i + k) % n
            pos[w2[c] % n] = c

    # 1. hops: eta_k times, the R left of (L, L, p_k) jumps right
    for k in range(m):
        for _ in range(eta[k]):
            do(pos[marked_tok[k]] - 3, 1)
    run = {k: hopR[k] + mainR[k] for k in range(m)}
    for k in range(
        m
    ):  # corridor normal form: p_k, run_k (T before the carrier for I/II), Lblock_k
        c0 = pos[marked_tok[k]]
        if kind[k] in ("I", "II"):
            seq = run[k][:-1] + [Ttok[k], run[k][-1]] + Lblock[k]
        else:
            seq = run[k] + Lblock[k]
        for j, t in enumerate(seq):
            assert pos[t] == (c0 + 1 + j) % n, ("normal form", k, j)
    # 2. beta = 2 defects: pair rule on the last two R's of the run
    for k in range(m):
        if kind[k] == "P":
            R1 = run[k][-2]
            do(pos[R1], 1, expect=2)
            do(pos[R1] - 3, 1)
    # 3. sweeps
    for k in range(m):
        Ck = len(run[k])
        if kind[k] == "normal":
            if Ck == 0:
                assert pl["T"][k] == 0
                continue
            assert Ck % 3 == pl["T"][k] and Ck % 3 in (0, 2)
            sweepers, span = Lblock[k][:beta], Ck + (Ck % 3 == 2)
        elif kind[k] == "P":
            Ce = Ck - 2
            assert Ck % 3 == pl["T"][k] and Ce % 3 in (0, 2)
            sweepers, span = Lblock[k][:2], Ce + (Ce % 3 == 2)
        else:
            rr = Ck
            assert rr % 3 == pl["T"][k]
            sweepers, span = [Ttok[k]], (rr - 1) + (kind[k] == "II")
        assert span % 3 == 0
        for t in sweepers:
            for _ in range(span // 3):
                do(pos[t] - 3, -1)
    # 4. beta = 1 defects: Codex residue-one gadget on (A_{r-2}, A_{r-1}, A_r, L, L, L, L)
    for k in range(m):
        if kind[k] in ("I", "II"):
            start = pos[run[k][-3]]
            assert (
                pos[run[k][-2]] == (start + 1) % n
                and pos[run[k][-1]] == (start + 2) % n
            )
            for j in range(4):
                assert pos[Lblock[k][j]] == (start + 3 + j) % n
            do(start, -1)
            do(start + 3, 1)
            do(start + 1, 1, expect=2)
            do(start + 1, 1)
    w1 = state["w"]
    code1 = right_code(w1)
    assert all(c % 3 == 0 for c in code1), "residue failure after the prefix"
    tail = fast_finish(w1)
    if tail is None:
        raise SpaceError(
            "no zero triple after the prefix (end_blocks prediction wrong?)"
        )
    return w0, state["word"] + tail, state["W"]


# ---------------------------------------------------------------- choices, mirror, certified entry point


def mirror_config(tau, gaps):
    m = len(tau)
    gaps2 = tuple(gaps[(-j - 1) % m] for j in range(m))
    tau2 = tuple((-tau[(-j) % m]) % m for j in range(m))
    return tau2, gaps2


def mirror_lift(w2):
    n = len(w2)
    return tuple(-w2[0] if c == 0 else n - w2[n - c] for c in range(n))


def mirror_word(word2, n):
    return [((-i - 3) % n, -d) for i, d in word2]


def rule_choice(P, shift):
    """The deterministic rule of the proof: first N_C points of each cycle, zero phases, defects at
    corridors 0, 1 (as many as L mod 3), the given hop shift."""
    L = P["a"] * P["b"] - P["q"]
    return dict(pattern=None, phases=None, defects=list(range(L % 3)), shift=shift)


def random_choice(P, rng):
    beta = P["b"] % 3
    Ns = residue_counts(P, beta)
    L = P["a"] * P["b"] - P["q"]
    return dict(
        pattern=[rng.sample(C, N) for C, N in zip(P["cycles"], Ns)],
        phases=[rng.randrange(3) for _ in P["cycles"]],
        defects=rng.sample(range(P["m"]), L % 3),
        shift=rng.randrange(3),
    )


def try_picture(tau, b, gaps, mode, rng, tries):
    """Find (P, pl, counts, C, arr) in one picture.  mode 'rule': the proof's rule (shift scan);
    'search': rule first, then random choices."""
    P = problem_any(tau, b, gaps)
    last = None
    cands = [rule_choice(P, s) for s in range(3)]
    if mode == "search":
        cands += [random_choice(P, rng) for _ in range(tries)]
    elif (
        mode == "random"
    ):  # stress test of Lemma C: arbitrary choices first, the rule only as a fallback
        cands = [random_choice(P, rng) for _ in range(tries)] + cands
    for ch in cands:
        pl = plan(P, ch)
        try:
            counts, C, arr = arrange(
                P, pl, rng if mode in ("search", "random") else None
            )
        except SpaceError as ex:
            last = ex
            continue
        return P, pl, counts, C, arr, ch
    raise SpaceError(str(last))


def certify(tau, b, gaps, rng=None, picture="auto", mode="rule", tries=40):
    """Explicit word for rho_b sigma at an offset with 3 !| b or 3 !| a (bad offsets: both); replayed on the
    original lift.  picture: 'direct', 'mirror', or 'auto' (larger L-supply first, then the other).
    """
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
        pics.reverse()  # mirror picture has L-supply a - D
    err = None
    for pic in pics:
        try:
            if pic == "direct":
                P, pl, counts, C, arr, ch = try_picture(tau, b, gaps, mode, rng, tries)
                w0, word, W = execute(P, pl, arr)
            else:
                tau2, gaps2 = mirror_config(tau, gaps)
                P, pl, counts, C, arr, ch = try_picture(
                    tau2, a, gaps2, mode, rng, tries
                )
                assert P["q"] == P0["q"], "q is not mirror invariant?"
                w2, word2, W = execute(P, pl, arr)
                w0, word = mirror_lift(w2), mirror_word(word2, n)
        except SpaceError as ex:
            err = ex
            continue
        break
    else:
        return {"status": "space", "msg": str(err), "n": n, "b": b, "m": m}
    # ---- independent final checks on the original instance
    assert q_order_deficit(tau) == P0["q"], "q differs from ORDER_DEFICIT's formula"
    p = perm_of(tau, b, gaps)
    assert all(w0[c] % n == p[c] for c in range(n)), "lift is not a lift of rho_b sigma"
    assert sum(w0[c] - c for c in range(n)) == 0
    disp = [w0[c] - c for c in range(n)]
    assert max(disp) - min(disp) <= n
    assert ell(w0) == L, ("lift length", ell(w0), L)
    assert check_path(w0, word), "word does not sort the lift"
    assert 3 * len(word) == L + W
    assert W == r_of_L(L) == 2 * (L % 3), (W, r_of_L(L))
    assert len(word) == g_of(L)
    assert len(word) <= D_of(n)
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
        "defects": pl["defects"],
        "kinds": sorted(set(pl["kind"])),
        "shift": ch["shift"],
        "rule": ch.get("pattern") is None and ch.get("phases") is None,
        "A": P0["A"],
        "Dd": P0["D"],
        "word": word,
        "lift": w0,
    }


def bad_bs(n):
    return [b for b in range(1, n) if b % 3 and (n - b) % 3 and abs(n - 2 * b) <= 3]


def half_bs(n):
    """Half-aligned offsets: exactly one of b, a divisible by 3 (one picture with beta != 0)."""
    return [
        b
        for b in range(1, n)
        if (b % 3 == 0) != ((n - b) % 3 == 0) and abs(n - 2 * b) <= 3
    ]


def offsets(n, kind):
    return {"bad": bad_bs, "half": half_bs}[kind](n)


def random_derangement(m, rng):
    while True:
        t = list(range(m))
        rng.shuffle(t)
        if all(t[i] != i for i in range(m)):
            return tuple(t)


if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    G0 = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    trials = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    mode = sys.argv[4] if len(sys.argv) > 4 else "rule"
    stat = {}
    for _ in range(trials):
        m = rng.randint(2, 8)
        tau = random_derangement(m, rng)
        gaps = [rng.randint(G0, G0 + 6) for _ in range(m)]
        n = m + sum(gaps)
        bs = bad_bs(n)
        if not bs:
            continue
        b = rng.choice(bs)
        res = certify(tau, b, gaps, rng, mode=mode)
        key = (res["status"], res.get("beta"), res.get("picture"))
        stat[key] = stat.get(key, 0) + 1
        if res["status"] != "ok":
            print(tau, gaps, b, res)
    print(stat)
    _ = itertools
