"""Builds lapx4.py from lapx3.py: adds the move LJUMP (a left-mover jumps left over three adjacent right-movers,
each of the three needs grows by 1 modulo 3) and a budget on the jumps of type (a)."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "lapx3.py", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old)
    s = s.replace(old, new)


rep('"""One lap with a loan, exactly the model of lapxdfa3.cpp, searched on single rings and replayed on real tokens.',
    '"""One lap with a loan and with LEFT JUMPS, searched on single rings and replayed on real tokens.\n\n'
    'As lapx3.py, plus the move LJUMP: a left-mover that stands right behind three adjacent right-movers of the list\n'
    'jumps left over them (a perfect left jump); each of the three needs grows by 1 modulo 3.  The number of jumps of\n'
    'type (a) is limited by the budget: twice their number may not exceed the sum of the skips h_i.\n'
    'Letters may have h = 0 (a right-mover that passes every left-mover) and any gap; the ring only has to be a\n'
    'lift without same-type crossings (h_prev <= g + h in reading order).\n\n'
    '(text of lapx3.py:) One lap with a loan, exactly the model of lapxdfa3.cpp.')
rep("def search(h, g, o, KG, jmax):\n    a = len(h)\n    bb = sum(g)",
    "LJ = True\nDEFER = True      # deferred pairs (Lemma 18); sound for tight rings only\n\n\ndef search(h, g, o, KG, jmax):\n    a = len(h)\n    budget = sum(h) // 2\n    bb = sum(g)")
rep("    def stores(lst):",
    "    def ljumps(lst):\n"
    "        if not LJ:\n"
    "            return\n"
    "        for p in range(len(lst) - 3):\n"
    "            x, y, z, l = lst[p], lst[p + 1], lst[p + 2], lst[p + 3]\n"
    "            if x == 0 or y == 0 or z == 0 or l != 0:\n"
    "                continue\n"
    "            if x[2] >= jmax or y[2] >= jmax or z[2] >= jmax:\n"
    "                continue\n"
    "            yield p, lst[:p] + (0, (x[0], (x[1] + 1) % 3, x[2] + 1, x[3]), (y[0], (y[1] + 1) % 3, y[2] + 1, y[3]), (z[0], (z[1] + 1) % 3, z[2] + 1, z[3])) + lst[p + 4:]\n\n"
    "    def stores(lst):")
rep("    def rec(phase, nread, lst, m, pk, X):\n        key = (phase, nread, lst, m, pk, X)",
    "    def rec(phase, nread, lst, m, pk, X, na=0):\n        if na > budget:\n            return False\n        key = (phase, nread, lst, m, pk, X, na)")
rep("            nxt = (x[0], x[1], x[2] + 1, x[3])\n            if len(larger) == 1:\n                u = w[larger[0]]\n                if x[1] == 0 or u[1] == 0:\n                    continue\n                w[larger[0]] = (u[0], u[1] - 1, u[2], 0)\n                nxt = (x[0], x[1] - 1, x[2] + 1, 0)\n            yield p, lst[:p] + (w[0], w[1], w[2], nxt) + lst[p + 4:]",
    "            nxt = (x[0], x[1], x[2] + 1, x[3])\n            ta = 0\n            if len(larger) == 1:\n                u = w[larger[0]]\n                if x[1] == 0 or u[1] == 0:\n                    continue\n                w[larger[0]] = (u[0], u[1] - 1, u[2], 0)\n                nxt = (x[0], x[1] - 1, x[2] + 1, 0)\n                ta = 1\n            yield (p, ta), lst[:p] + (w[0], w[1], w[2], nxt) + lst[p + 4:]")
# phase G
rep('            for p, new in jumps(lst):\n                ops.append(("JUMP", p))\n                if rec("G", nread, new, m, pk, X):\n                    return True\n                ops.pop()',
    '            for (p, ta), new in jumps(lst):\n                ops.append(("JUMP", p))\n                if rec("G", nread, new, m, pk, X, na + ta):\n                    return True\n                ops.pop()\n'
    '            for p, new in ljumps(lst):\n                ops.append(("LJUMP", p))\n                if rec("G", nread, new, m, pk, X, na):\n                    return True\n                ops.pop()')
rep('                        if rec("M", nread, lst, m, 1 if has3(X[:first]) else 0, X[first:]):',
    '                        if rec("M", nread, lst, m, 1 if has3(X[:first]) else 0, X[first:], na):')
rep('                    if rec("G", nread, new, m + 1, pk, X):', '                    if rec("G", nread, new, m + 1, pk, X, na):')
rep('                if rec("G", nread, lst[:last], m, pk, lst[last:] + X):', '                if rec("G", nread, lst[:last], m, pk, lst[last:] + X, na):')
rep('                    if rec("G", nread + 1, new, m - j, pk, X):', '                    if rec("G", nread + 1, new, m - j, pk, X, na):')
# phase M
rep('                    if rec("W", nread, new, 0, pk, ()):', '                    if rec("W", nread, new, 0, pk, (), na):')
rep('            for p, new in jumps(lst):\n                ops.append(("JUMP", p))\n                if rec("M", nread, new, m, pk, X):\n                    return True\n                ops.pop()',
    '            for (p, ta), new in jumps(lst):\n                ops.append(("JUMP", p))\n                if rec("M", nread, new, m, pk, X, na + ta):\n                    return True\n                ops.pop()\n'
    '            for p, new in ljumps(lst):\n                ops.append(("LJUMP", p))\n                if rec("M", nread, new, m, pk, X, na):\n                    return True\n                ops.pop()')
rep('                    if rec("M", nread, new, m + 1, pk, X):', '                    if rec("M", nread, new, m + 1, pk, X, na):')
rep('                    if rec("M", nread, lst[:last], m, pk or tail >= 3, X):', '                    if rec("M", nread, lst[:last], m, pk or tail >= 3, X, na):')
rep("                    if t[3] == 1 and tp[3] == 1 and tp[0] > t[0]:",
    "                    if DEFER and t[3] == 1 and tp[3] == 1 and tp[0] > t[0] and t[1] == 1 and tp[1] == 1 and na + 1 <= budget:")
rep('                        if rec("M", nread, lst[:prev], m, pk or tail >= 3 or last - prev - 1 >= 3, X):',
    '                        if rec("M", nread, lst[:prev], m, pk or tail >= 3 or last - prev - 1 >= 3, X, na + 1):')
rep('                    if rec("M", nread + 1, new, m - j, pk, X):', '                    if rec("M", nread + 1, new, m - j, pk, X, na):')
rep("                    new = ((nread, need[c], m - j, 1 if need[c] == 1 else 0),) + (0,) * (g[c] + 3 * j) + lst",
    "                    new = ((nread, need[c], m - j, 1),) + (0,) * (g[c] + 3 * j) + lst")
# phase W
rep('        for p, new in jumps(lst):\n            ops.append(("JUMP", p))\n            if rec("W", nread, new, m, pk, X):\n                return True\n            ops.pop()',
    '        for (p, ta), new in jumps(lst):\n            ops.append(("JUMP", p))\n            if rec("W", nread, new, m, pk, X, na + ta):\n                return True\n            ops.pop()\n'
    '        for p, new in ljumps(lst):\n            ops.append(("LJUMP", p))\n            if rec("W", nread, new, m, pk, X, na):\n                return True\n            ops.pop()')
rep('                if rec("W", nread, lst[:last], m, pk or len(lst) - 1 - last >= 3, X):',
    '                if rec("W", nread, lst[:last], m, pk or len(lst) - 1 - last >= 3, X, na):')
# replay: left jump
rep('        elif op[0] == "STORE":\n            i = op[1]\n            for q in range(i - 1, -1, -1):',
    '        elif op[0] == "LJUMP":\n            p = op[1]\n            ljump_real(R, S + 3 * m + p)\n            lst[p], lst[p + 1], lst[p + 2], lst[p + 3] = lst[p + 3], lst[p], lst[p + 1], lst[p + 2]\n'
    '        elif op[0] == "STORE":\n            i = op[1]\n            for q in range(i - 1, -1, -1):')
rep("def replay(h, g, o, ops):",
    "def ljump_real(R, s):\n"
    "    # the token at s + 3 jumps left over the three tokens at s, s + 1, s + 2; it must be smaller than all three\n"
    "    n = R.n\n"
    "    vals = [R.T(s + i) for i in range(4)]\n"
    "    if not (vals[3] < vals[0] and vals[3] < vals[1] and vals[3] < vals[2]):\n"
    "        raise AssertionError(\"left jump at %d is not perfect\" % s)\n"
    "    new = [vals[3], vals[0], vals[1], vals[2]]\n"
    "    for i in range(4):\n"
    "        q = s + i\n"
    "        R.t[q % n] = new[i] - n * (q // n)\n"
    "    R.moves += 1\n\n\n"
    "def replay(h, g, o, ops):")
rep("        psi = sum((x - b) % 3 for x in hh)\n        want = (a * b - sum(hh) + psi) // 3\n        if L.moves != want or 2 * L.typea != psi:\n            raise AssertionError(\"wrong count: %d moves, expected %d\" % (L.moves, want))",
    "        if 3 * L.moves != a * b - sum(hh) + 2 * L.typea or 2 * L.typea > sum(hh):\n            raise AssertionError(\"wrong count: %d moves, %d of type (a)\" % (L.moves, L.typea))")
open(W + "lapx4.py", "w", encoding="utf-8").write(s)
print("written lapx4.py")
