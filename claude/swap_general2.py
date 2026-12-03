"""Scheduler on top of swap_general.py: tries both matchings, several placements of the outer right-movers and
every order of the pair hops (depth-first, on copies of the verified state).  Reports how many swap sets are
sorted in a*b/3 moves and prints the ones that no variant handles.
usage: swap_general2.py n b trials seed [max_swaps]"""
import copy
import random
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import swap_general as sg
import os
HALF = os.environ.get("HALF", "0") == "1"


def build(n, b, starts, off, style):
    a = n - b
    e = len(starts)
    pi = list(range(n))
    for p in starts:
        if p == n - 1:
            pi[p], pi[0] = n, -1
        else:
            pi[p], pi[p + 1] = pi[p + 1], pi[p]
    arr = [(pi[p] + b) % n for p in range(n)]
    arcs = [((starts[j] + 2) % n, (starts[(j + 1) % e] - starts[j]) % n - 2) for j in range(e)]
    typ = [None] * n
    for p in starts:
        typ[p] = 1
        typ[(p + 1) % n] = 0
    inner = [j for j in range(e) if (j - off) % 2 == 0]
    if sum(arcs[j][1] for j in inner) > b - e:
        return None
    pairs = []
    for j in inner:
        s, f = arcs[j]
        for i in range(f):
            typ[(s + i) % n] = 1
        pairs.append(((starts[j] + 1) % n, (starts[(j + 1) % e] + 1) % n))
    outer = [arcs[j] for j in range(e) if j not in inner]
    needL = b - sum(1 for v in typ if v == 1)
    cap = sum(f for s0, f in outer)
    needR = cap - needL
    if needL < 0 or needR < 0:
        return None
    nr = [0] * len(outer)
    if style in (0, 1):
        for k, (s0, f) in enumerate(outer):
            if needR > 0 and f >= 1 and (style == 1 or f % 3 != 0):
                nr[k] = 1
                needR -= 1
    order = list(range(len(outer)))
    if style == 2:
        order.reverse()
    for k in order:
        s0, f = outer[k]
        add = min(needR, f - nr[k])
        nr[k] += add
        needR -= add
    if needR:
        return None
    for k, (s0, f) in enumerate(outer):
        for i in range(f):
            if style == 3:
                typ[(s0 + i) % n] = 0 if i < nr[k] else 1          # right-movers first
            else:
                typ[(s0 + i) % n] = 1 if i < f - nr[k] else 0      # right-movers last
    tgt = [pi[p] + b - n * typ[p] for p in range(n)]
    st = sg.St(tgt, typ)
    assert st.len == a * b - e
    return st, pairs, arr


def try_pair(st, pa, pc, half):
    """half = True: only the move of type 2 (the sweep absorbs the return crossing); needs 2 - s left-movers
    after C.  half = False: both moves; needs two left-movers after C."""
    n = st.n
    A, C = pa, pc
    while st.gap(st.pos(A)) >= 3:
        st.hop(A)
    s = st.gap(st.pos(A))
    assert st.ident[(st.pos(A) + s + 1) % n] == C and s <= 2
    if half:
        st.ensure_gap(C, 2 - s)
        st.jump_right(st.pos(A), -1)
        return
    st.ensure_gap(C, 2)
    st.jump_right(st.pos(A), -1)
    st.jump_right(st.pos(C), -3)


def dfs(st, remaining, budget):
    if not remaining:
        c = st.codes()
        n = st.n
        if all(v % 3 == 0 for v in c) and any(c[p] == 0 and c[(p + 1) % n] == 0 and c[(p + 2) % n] == 0 for p in range(n)):
            return st
        return None
    for k in range(len(remaining)):
        for half in (False, True):
            if budget[0] <= 0:
                return None
            budget[0] -= 1
            s2 = copy.deepcopy(st)
            try:
                try_pair(s2, remaining[k][0], remaining[k][1], half)
            except AssertionError:
                continue
            r = dfs(s2, remaining[:k] + remaining[k + 1:], budget)
            if r is not None:
                return r
    return None


def solve(n, b, starts):
    a = n - b
    for off in (0, 1):
        for style in (0, 1, 2, 3):
            built = build(n, b, starts, off, style)
            if built is None:
                continue
            st, pairs, arr = built
            res = dfs(st, pairs, [1500])
            if res is None:
                continue
            sg.sweep(res)
            assert all(res.tgt[p] == p for p in range(n))
            y = list(arr)
            for (s, d) in res.moves:
                sg.apply_move(y, s, d)
            assert y == list(range(n)) and 3 * len(res.moves) == a * b
            return True
    return False


def main():
    n, b, trials, seed = [int(v) for v in sys.argv[1:5]]
    maxsw = int(sys.argv[5]) if len(sys.argv) > 5 else n // 2
    rng = random.Random(seed)
    ok = bad = 0
    shown = 0
    for _ in range(trials):
        e = 2 * rng.randint(1, max(1, maxsw // 2))
        found = False
        for _try in range(200):
            starts = sorted(rng.sample(range(n), e))
            if all((starts[(i + 1) % e] - starts[i]) % n >= 2 for i in range(e)):
                found = True
                break
        if not found:
            continue
        if solve(n, b, starts):
            ok += 1
        else:
            bad += 1
            if shown < 6:
                shown += 1
                print("   not handled:", starts)
    print("n=%d b=%d: sorted in a*b/3 moves: %d, not handled by this construction: %d" % (n, b, ok, bad))


if __name__ == "__main__":
    main()
