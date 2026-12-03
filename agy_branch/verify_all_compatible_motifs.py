"""
Standalone zero-shortcut replay verifier for all six unconditional all-height,
all-ordering compatible-code waste-6 motif compilers:
  1. (1, 0):    (0, A, 0, 0, B)         for n >= 5 and all A, B in 3*Z_{>0}
  2. (0, 1, 1): (0, 0, P, 0, Q, 0)      for n >= 6 and all P, Q in 3*Z_{>0}
  3. (1, 2):    (0, A, 0, B, C, 0)      for n >= 6 and all A, B, C in 3*Z_{>0}
  4. (0, 2):    (X, 0, 0, B, C, 0)      for n >= 6 and all X, B, C in 3*Z_{>0}
  5. (0, 3):    (0, 0, A, B, C, 0)      for n >= 6 and all A, B, C in 3*Z_{>0}
  6. (3, 0):    (0, A, B, C, 0, 0)      for n >= 6 and all A, B, C in 3*Z_{>0}

Every test decodes the literal degree-zero affine permutation via `source_from_code(c)`,
executes the literal wrapped 4-cycle word via `apply_affine(w, word)`, and asserts:
  - `apply_affine(w, word) == list(range(n))`
  - `len(word) <= sum(c) // 3 + 2`  (waste = 3*len(word) - ell(w) in {0, 6})!
"""

from itertools import product
from pathlib import Path
from random import Random
import sys

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from wrapped4_bridge import apply_affine, source_from_code


def jump_code(c, start, direction):
    n = len(c)
    out = list(c)
    idx = [(start + k) % n for k in range(4)]
    u = [c[k] for k in idx]
    delta = 0
    if direction == 1:
        x = u[0]
        nb = []
        for y in u[1:]:
            if x > y:
                x -= 1
                nb.append(y)
                delta -= 1
            else:
                nb.append(y + 1)
                delta += 1
        vals = nb + [x]
    else:
        x = u[3]
        nb = []
        for y in reversed(u[:3]):
            if y > x:
                nb.append(y - 1)
                delta -= 1
            else:
                x += 1
                nb.append(y)
                delta += 1
        vals = [x] + list(reversed(nb))
    for k, v in zip(idx, vals):
        out[k] = v
    return out, delta


class CompilerState:
    def __init__(self, code):
        self.n = len(code)
        self.c = list(code)
        self.word = []
        self.waste = 0

    def find_packet(self):
        for i in range(self.n):
            if self.c[i] == 0 and self.c[(i + 1) % self.n] == 0 and self.c[(i + 2) % self.n] == 0:
                return i
        return None

    def R(self, i):
        i %= self.n
        self.c, d = jump_code(self.c, i, +1)
        self.word.append(i + 1)
        self.waste += 3 + d

    def L(self, i):
        i %= self.n
        self.c, d = jump_code(self.c, i, -1)
        self.word.append(-(i + 1))
        self.waste += 3 + d

    def sweep_packet_to(self, packet, target, protected_indices):
        packet %= self.n
        target %= self.n
        prot = {p % self.n for p in protected_indices}
        steps = 0
        while packet != target:
            assert all(self.c[(packet + k) % self.n] == 0 for k in range(3))
            head = (packet - 1) % self.n
            assert head not in prot and self.c[head] % 3 == 0, (head, self.c)
            if self.c[head] > 0:
                self.R(head)
            packet = head
            steps += 1
            assert steps <= self.n
        return packet

    def finish_from_packet(self, packet):
        packet %= self.n
        assert all(x % 3 == 0 for x in self.c), self.c
        assert all(self.c[(packet + k) % self.n] == 0 for k in range(3)), (packet, self.c)
        while any(self.c):
            head = (packet - 1) % self.n
            if self.c[head] > 0:
                w_before = self.waste
                self.R(head)
                assert self.waste == w_before
            packet = head


def close_r1_pair(st: CompilerState, core: int, packet: int):
    n = st.n
    core %= n
    while True:
        U, V = st.c[core], st.c[(core + 1) % n]
        assert U % 3 == 1 and V % 3 == 1 and V >= 1 and U >= V + 3, (U, V)
        packet = st.sweep_packet_to(packet, (core + 2) % n, (core, core + 1))
        if V >= 4:
            st.R(core + 1)
            st.R(core)
            packet = core
            core = (core + 3) % n
        else:
            st.R(core + 1)
            st.R(core)
            st.L(core + 1)
            st.finish_from_packet(core)
            return


def close_r1_spaced_pair(st: CompilerState, core: int, packet: int):
    n = st.n
    core %= n
    while True:
        U, Z, V = st.c[core], st.c[(core + 1) % n], st.c[(core + 2) % n]
        assert Z == 0 and U % 3 == 1 and V % 3 == 1 and V >= 1 and U >= V + 3, (U, Z, V)
        packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
        if V >= 4:
            st.R(core + 2)
            st.R(core)
            packet = core
            core = (core + 3) % n
        else:
            st.R(core + 2)
            st.R(core)
            st.L(core + 2)
            st.finish_from_packet(core)
            return


def close_protected_r1_last_core(st: CompilerState, core: int, packet: int):
    n = st.n
    core %= n
    while True:
        B, C, R = st.c[core], st.c[(core + 1) % n], st.c[(core + 2) % n]
        assert B % 3 == 0 and C % 3 == 0 and R % 3 == 1 and R >= 1 and min(B, C) >= R + 2, (B, C, R)
        packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
        if R >= 4:
            st.L(core)
            st.L(core + 1)
            st.L(core + 2)
            packet = core
            core = (core + 3) % n
        else:
            st.L(core)
            st.R(core + 1)
            st.R(core + 1)
            st.finish_from_packet(core)
            return


def close_r2_last_core(st: CompilerState, core: int, packet: int):
    n = st.n
    core %= n
    while True:
        B, H, R = st.c[core], st.c[(core + 1) % n], st.c[(core + 2) % n]
        assert B % 3 == 0 and H % 3 == 0 and R % 3 == 2 and R >= 2 and B >= R + 1, (B, H, R)
        packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
        if R > 2 and H > 0:
            st.L(core)
            st.L(core + 1)
            st.L(core + 2)
            packet = core
            core = (core + 3) % n
        elif R > 2 and H == 0:
            st.R(core + 2)
            st.R(core)
            packet = core
            core = (core + 3) % n
        elif R == 2 and H > 0:
            st.R(core)
            st.L(core + 1)
            st.L(core)
            st.R(core + 1)
            st.finish_from_packet(core)
            return
        else:
            st.L(core)
            st.L(core + 1)
            st.L(core)
            st.finish_from_packet(core)
            return


def close_r2_first_core(st: CompilerState, core: int, packet: int):
    n = st.n
    core %= n
    while True:
        R, U, V = st.c[core], st.c[(core + 1) % n], st.c[(core + 2) % n]
        assert R % 3 == 2 and U % 3 == 0 and V % 3 == 0 and U >= V + 3 and V >= R + 1, (R, U, V)
        packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
        if R > 2:
            st.L(core)
            st.L(core + 1)
            st.L(core + 2)
            packet = core
            core = (core + 3) % n
        else:
            st.L(core)
            st.L(core + 1)
            close_r1_pair(st, (core + 3) % n, core)
            return


def reduce_r2_triple_zero_waste(st: CompilerState, core: int, packet: int):
    n = st.n
    core %= n
    while min(st.c[core], st.c[(core + 1) % n], st.c[(core + 2) % n]) > 2:
        packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
        st.L(core)
        st.L(core + 1)
        st.L(core + 2)
        packet = core
        core = (core + 3) % n

    u, v, w = st.c[core], st.c[(core + 1) % n], st.c[(core + 2) % n]
    packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
    st.L(core)
    st.L(core + 1)
    assert all(x % 3 == 0 for x in st.c), st.c
    pkt = st.find_packet()
    if pkt is not None:
        st.finish_from_packet(pkt)
        return
    if v == 2:
        compile_motif_0_1_1(st, core)
        return
    assert w == 2
    compile_motif_0_2(st, (core - 1) % n)


def compile_motif_1_0(st: CompilerState, s: int):
    pkt = st.find_packet()
    if pkt is not None:
        st.finish_from_packet(pkt)
        return
    n = st.n
    s %= n
    z0, A, z2, z3, B = (st.c[(s + k) % n] for k in range(5))
    assert z0 == 0 and z2 == 0 and z3 == 0 and A > 0 and B > 0
    if A > B:
        st.R(s + 1)
        st.finish_from_packet(s)
    else:
        st.R(s + 1)
        close_r1_pair(st, (s + 3) % n, s)


def compile_motif_0_1_1(st: CompilerState, s: int):
    pkt = st.find_packet()
    if pkt is not None:
        st.finish_from_packet(pkt)
        return
    n = st.n
    s %= n
    z0, z1, P, z3, Q, z5 = (st.c[(s + k) % n] for k in range(6))
    assert z0 == 0 and z1 == 0 and z3 == 0 and z5 == 0 and P > 0 and Q > 0
    if P > Q:
        st.R(s + 2)
        st.finish_from_packet(s)
    else:
        st.R(s + 2)
        close_r1_spaced_pair(st, (s + 3) % n, s)


def compile_motif_1_2(st: CompilerState, s: int):
    pkt = st.find_packet()
    if pkt is not None:
        st.finish_from_packet(pkt)
        return
    n = st.n
    s %= n
    z0, A, z2, B, C, z5 = (st.c[(s + k) % n] for k in range(6))
    assert z0 == 0 and z2 == 0 and z5 == 0 and min(A, B, C) > 0
    if A <= B and A <= C:
        st.R(s + 1)
        st.L(s + 2)
        close_protected_r1_last_core(st, (s + 3) % n, s)
    elif B < A <= C:
        st.R(s + 1)
        st.L(s + 2)
        close_r2_first_core(st, (s + 3) % n, s)
    elif C < A <= B:
        st.R(s + 1)
        st.L(s + 2)
        core = (s + 3) % n
        packet = s
        while st.c[(core + 1) % n] > 2:
            packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
            st.L(core)
            st.L(core + 1)
            st.L(core + 2)
            packet = core
            core = (core + 3) % n
        packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
        p = (core + 1) % n
        st.L(p + 1)
        st.L(p)
        st.L(p + 1)
        st.finish_from_packet(p)
    else:
        st.R(s + 1)
        st.L(s + 2)
        reduce_r2_triple_zero_waste(st, (s + 3) % n, s)


def compile_motif_0_2(st: CompilerState, s: int):
    pkt = st.find_packet()
    if pkt is not None:
        st.finish_from_packet(pkt)
        return
    n = st.n
    s %= n
    X, z1, z2, B, C, z5 = (st.c[(s + k) % n] for k in range(6))
    assert z1 == 0 and z2 == 0 and z5 == 0 and min(X, B, C) > 0
    if X > B:
        st.R(s)
        st.L(s + 2)
        reduce_r2_triple_zero_waste(st, (s + 3) % n, s)
    elif B >= C:
        st.R(s)
        st.L(s + 2)
        close_r2_last_core(st, (s + 3) % n, s)
    else:
        st.R(s)
        st.L(s + 2)
        core = (s + 3) % n
        packet = s
        while st.c[(core + 1) % n] > 0:
            packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
            st.L(core)
            st.L(core + 1)
            st.L(core + 2)
            packet = core
            core = (core + 3) % n
        while st.c[core] > 3:
            packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
            st.R(core + 2)
            st.R(core)
            packet = core
            core = (core + 3) % n
        packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
        st.L(core)
        st.L(core + 1)
        st.L(core)
        st.finish_from_packet(core)


def compile_motif_0_3(st: CompilerState, s: int):
    pkt = st.find_packet()
    if pkt is not None:
        st.finish_from_packet(pkt)
        return
    n = st.n
    s %= n
    z0, z1, A, B, C, z5 = (st.c[(s + k) % n] for k in range(6))
    assert z0 == 0 and z1 == 0 and z5 == 0 and min(A, B, C) > 0
    st.L(s + 2)
    reduce_r2_triple_zero_waste(st, (s + 3) % n, s)


def compile_motif_3_0(st: CompilerState, s: int):
    pkt = st.find_packet()
    if pkt is not None:
        st.finish_from_packet(pkt)
        return
    n = st.n
    s %= n
    z0, A, B, C, z4, z5 = (st.c[(s + k) % n] for k in range(6))
    assert z0 == 0 and z4 == 0 and z5 == 0 and min(A, B, C) > 0
    st.L(s + 1)
    st.L(s + 2)
    core = (s + 3) % n
    packet = s
    while min(st.c[core], st.c[(core + 1) % n], st.c[(core + 2) % n]) > 1:
        packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
        st.L(core)
        st.L(core + 1)
        st.L(core + 2)
        packet = core
        core = (core + 3) % n
    packet = st.sweep_packet_to(packet, (core + 3) % n, (core, core + 1, core + 2))
    st.L(core)
    assert all(x % 3 == 0 for x in st.c), st.c
    pkt = st.find_packet()
    if pkt is not None:
        st.finish_from_packet(pkt)
        return
    P, Q, R = st.c[(core + 1) % n], st.c[(core + 2) % n], st.c[(core + 3) % n]
    if P == 0:
        compile_motif_0_2(st, (core - 1) % n)
    elif Q == 0:
        compile_motif_1_0(st, (core + 2) % n)
    else:
        raise AssertionError("Unreachable")


def check_case(code, fn, anchor):
    n = len(code)
    w = source_from_code(code)
    ell = sum(code)
    st = CompilerState(code)
    fn(st, anchor)
    assert st.waste in (0, 6), (code, anchor, st.waste)
    assert len(st.word) == (ell + st.waste) // 3
    assert apply_affine(w, st.word) == list(range(n)), (code, anchor)
    return len(st.word)


def run_all_tests():
    rng = Random(20261122)
    levels = (3, 6, 9, 12)
    for name, fn, min_n, arity, builder in [
        ("(1,0)",   compile_motif_1_0,   5, 2, lambda h: [0, h[0], 0, 0, h[1]]),
        ("(0,1,1)", compile_motif_0_1_1, 6, 2, lambda h: [0, 0, h[0], 0, h[1], 0]),
        ("(1,2)",   compile_motif_1_2,   6, 3, lambda h: [0, h[0], 0, h[1], h[2], 0]),
        ("(0,2)",   compile_motif_0_2,   6, 3, lambda h: [h[0], 0, 0, h[1], h[2], 0]),
        ("(0,3)",   compile_motif_0_3,   6, 3, lambda h: [0, 0, h[0], h[1], h[2], 0]),
        ("(3,0)",   compile_motif_3_0,   6, 3, lambda h: [0, h[0], h[1], h[2], 0, 0]),
    ]:
        tested = moves = 0
        for h in product(levels, repeat=arity):
            base = builder(h)
            for tail in ([], [3], [6, 0, 9], [12, 3, 0, 6]):
                raw = base + tail
                n = len(raw)
                if n < min_n:
                    continue
                for shift in (0, 1, 3, n - 2, n - 1):
                    c = [raw[(i - shift) % n] for i in range(n)]
                    moves += check_case(c, fn, shift)
                    tested += 1
        for _ in range(150):
            h = [3 * rng.randint(1, 12) for _ in range(arity)]
            tail_len = rng.randint(1, 18)
            tail = [0 if rng.random() < 0.35 else 3 * rng.randint(1, 12) for _ in range(tail_len)]
            raw = builder(h) + tail
            n = len(raw)
            shift = rng.randrange(n)
            c = [raw[(i - shift) % n] for i in range(n)]
            moves += check_case(c, fn, shift)
            tested += 1
        print(f"Motif {name:7s}: {tested:4d} complete affine replays PASSED ({moves:6d} wrapped 4-cycles)")

    c3 = [0, 9, 0, 9, 6] * 3 + [0, 9, 0, 9, 3]
    mv_c3 = check_case(c3, compile_motif_1_2, 0)
    assert mv_c3 == 33
    print(f"Explicit c3 ((20,8,9,4,6,1) minimum lift, ell=93): sorted in {mv_c3} <= B_20(odd)=33 moves!")


if __name__ == "__main__":
    run_all_tests()
