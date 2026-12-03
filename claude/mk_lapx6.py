"""Builds lapx6.py from lapx3.py: participation counts instead of needs, for b = 1 or 2 modulo 3.

A right-mover with code c must take part in p jumps of type (a) with p = -c modulo 3.  The least such p is the
need of lapx3.py.  Here a right-mover may enter with p + 3 instead (an "upgrade"): its code is then divisible by
3 when it first pairs, which the potential rule forbids, but the word is still a word and its waste is still
twice the number of jumps of type (a).  The total number of upgrades is limited by UPMAX, so that the waste
stays within the budget e + delta.
"""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "lapx3.py", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old)
    s = s.replace(old, new)


rep("def search(h, g, o, KG, jmax):\n    a = len(h)\n    bb = sum(g)",
    "UPMAX = 0        # largest number of upgraded right-movers in a ring (set by the caller)\nUPMOD = 0        # if > 0: only right-movers whose reading index is UPRES modulo UPMOD may be upgraded\nUPRES = 2\n\n\ndef search(h, g, o, KG, jmax):\n    a = len(h)\n    bb = sum(g)")
# state gets the number of upgrades used
rep("    def rec(phase, nread, lst, m, pk, X):\n        key = (phase, nread, lst, m, pk, X)",
    "    def rec(phase, nread, lst, m, pk, X, nu=0):\n        key = (phase, nread, lst, m, pk, X, nu)")
for old in ('if rec("M", nread, lst, m, 1 if has3(X[:first]) else 0, X[first:]):',
            'if rec("M", 0, (), 0, 0, ()):',
            'if rec("G", nread, new, m, pk, X):',
            'if rec("G", nread, new, m + 1, pk, X):',
            'if rec("G", nread, lst[:last], m, pk, lst[last:] + X):',
            'if rec("W", nread, new, 0, pk, ()):',
            'if rec("M", nread, new, m, pk, X):',
            'if rec("M", nread, new, m + 1, pk, X):',
            'if rec("M", nread, lst[:last], m, pk or tail >= 3, X):',
            'if rec("M", nread, lst[:prev], m, pk or tail >= 3 or last - prev - 1 >= 3, X):',
            'if rec("W", nread, new, m, pk, X):',
            'if rec("W", nread, lst[:last], m, pk or len(lst) - 1 - last >= 3, X):'):
    rep(old, old[:-2] + ", nu):")
# ADD in the gadget phase: with or without an upgrade
rep('                    new = ((nread, need[c], m - j, 0),) + (0,) * (g[c] + 3 * j) + lst\n'
    '                    if len(new) > LMAX:\n'
    '                        continue\n'
    '                    ops.append(("ADD", j))\n'
    '                    if rec("G", nread + 1, new, m - j, pk, X):\n'
    '                        return True\n'
    '                    ops.pop()',
    '                    for up in ((0, 1) if (nu < UPMAX and (UPMOD == 0 or nread % UPMOD == UPRES)) else (0,)):\n'
    '                        new = ((nread, need[c] + 3 * up, m - j, 0),) + (0,) * (g[c] + 3 * j) + lst\n'
    '                        if len(new) > LMAX:\n'
    '                            continue\n'
    '                        ops.append(("ADD", j))\n'
    '                        if rec("G", nread + 1, new, m - j, pk, X, nu + up):\n'
    '                            return True\n'
    '                        ops.pop()')
rep('                    new = ((nread, need[c], m - j, 1 if need[c] == 1 else 0),) + (0,) * (g[c] + 3 * j) + lst\n'
    '                    if len(new) > LMAX:\n'
    '                        continue\n'
    '                    ops.append(("ADD", j))\n'
    '                    if rec("M", nread + 1, new, m - j, pk, X):\n'
    '                        return True\n'
    '                    ops.pop()',
    '                    for up in ((0, 1) if (nu < UPMAX and (UPMOD == 0 or nread % UPMOD == UPRES)) else (0,)):\n'
    '                        new = ((nread, need[c] + 3 * up, m - j, 1 if (need[c] == 1 and up == 0) else 0),) + (0,) * (g[c] + 3 * j) + lst\n'
    '                        if len(new) > LMAX:\n'
    '                            continue\n'
    '                        ops.append(("ADD", j))\n'
    '                        if rec("M", nread + 1, new, m - j, pk, X, nu + up):\n'
    '                            return True\n'
    '                        ops.pop()')
# the replay must not insist on the potential rule: use a jump that only checks the order
rep('            R.jump(S + 3 * m + p, "any")',
    '            jump_any(R, S + 3 * m + p)')
rep("def replay(h, g, o, ops):",
    "def jump_any(R, s):\n"
    "    # right jump over three smaller tokens, or over two smaller and one larger one (no potential rule)\n"
    "    n = R.n\n"
    "    vals = [R.T(s + i) for i in range(4)]\n"
    "    sm = sum(1 for i in (1, 2, 3) if vals[i] < vals[0])\n"
    "    if sm == 2:\n"
    "        R.typea += 1\n"
    "    elif sm != 3:\n"
    "        raise AssertionError(\"illegal jump at %d\" % s)\n"
    "    new = [vals[1], vals[2], vals[3], vals[0]]\n"
    "    for i in range(4):\n"
    "        q = s + i\n"
    "        R.t[q % n] = new[i] - n * (q // n)\n"
    "    R.moves += 1\n\n\n"
    "def replay(h, g, o, ops):")
# count: 3 * moves = L + 2 * typea, with L = ab - sum h
rep("        psi = sum((x - b) % 3 for x in hh)\n        want = (a * b - sum(hh) + psi) // 3\n        if L.moves != want or 2 * L.typea != psi:\n            raise AssertionError(\"wrong count: %d moves, expected %d\" % (L.moves, want))",
    "        if 3 * L.moves != a * b - sum(hh) + 2 * L.typea:\n            raise AssertionError(\"wrong count: %d moves, %d of type (a)\" % (L.moves, L.typea))\n        LASTW[0] = 2 * L.typea")
rep("def parse(line):", "LASTW = [0]\n\n\ndef parse(line):")
open(W + "lapx6.py", "w", encoding="utf-8").write(s)
print("written lapx6.py")
