"""Proof by automaton of the static covering lemma.

Cyclic word delta_1 .. delta_a over the alphabet ALPH.  Wanted: x_i in {0,1,2}, y_i in {0,1} with y_i = 0 when
x_i = 0, such that p_i = x_i + y_i + x_(i-1) + y_(i-2) lies in allowed(delta_i):
    delta = 0 : {0}          (a token without budget must not take part)
    delta = 1 : {1}
    delta = 2 : {2}
    delta = 3 : {0, 3}
State after position i: (x_i, y_i, y_(i-1)).  A cyclic word is good iff some state s admits a walk s -> s.
The subset construction is run on sets of pairs (start state, current state); it is finite, so exploring all
reachable subsets decides the statement for every length.  We also carry the parity of the sum of the letters
and min(length, 3).   usage: jump_cover_automaton.py [letters, default 123]"""
import sys
from collections import deque

ALLOWED = {0: {0}, 1: {1}, 2: {2}, 3: {0, 3}}
XY = [(0, 0), (1, 0), (1, 1), (2, 0), (2, 1)]
STATES = [(x, y, yp) for (x, y) in XY for yp in (0, 1)]


def step(pairs, letter):
    out = set()
    for (s0, (x, y, yp)) in pairs:
        for (x2, y2) in XY:
            p = x2 + y2 + x + yp
            if p in ALLOWED[letter]:
                out.add((s0, (x2, y2, y)))
    return frozenset(out)


def main():
    letters = [int(c) for c in (sys.argv[1] if len(sys.argv) > 1 else "123")]
    start = (frozenset((s, s) for s in STATES), 0, 0)
    seen = {start: None}
    dq = deque([start])
    bad = []
    while dq:
        st = dq.popleft()
        pairs, par, ln = st
        for c in letters:
            nxt = (step(pairs, c), (par + c) % 2, min(ln + 1, 3))
            if nxt not in seen:
                seen[nxt] = (st, c)
                dq.append(nxt)
    for st in seen:
        pairs, par, ln = st
        if ln >= 3 and par == 0:
            if not any(s0 == s for (s0, s) in pairs):
                bad.append(st)
    print("alphabet %s: reachable subset states %d; even-sum words of length >= 3 without covering: %d classes" % (letters, len(seen), len(bad)))
    for st in bad[:8]:
        # reconstruct one shortest word
        w = []
        cur = st
        while seen[cur] is not None:
            prev, c = seen[cur]
            w.append(c); cur = prev
        print("    example word:", "".join(map(str, reversed(w))))


main()
