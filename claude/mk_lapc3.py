"""Builds lapc3.py from lapc2.py: adds the DUMP move of lapg_core.h and a replay that knows about dumped triples."""
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "lapc2.py", encoding="utf-8").read()


def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old)
    s = s.replace(old, new)


rep("BIG = 1000\n", "BIG = 1000\nDUMP = True      # three zeros with only right-movers on their left may be given up for good\n")
rep("KMOV = 3; LMAX = 10; OMAX = 11; MCAP = 2; SMAX = 1; CMAX = 4; OMIN = -2; CINIT = 0",
    "KMOV = 3; LMAX = 9; OMAX = 8; MCAP = 1; SMAX = 1; CMAX = 5; OMIN = -8; CINIT = 3")
# DUMP move: before STORE
rep("        if m < MCAP:\n            for i in range(L - 2):",
    "        if DUMP:\n"
    "            for i in range(L - 2):\n"
    "                if lst[i] == 0 and lst[i + 1] == 0 and lst[i + 2] == 0:\n"
    "                    if all(isinstance(t, tuple) for t in lst[:i]) and all((not isinstance(t, tuple)) or t[1] - 3 >= OMIN for t in lst[i + 3:]):\n"
    "                        ops.append((\"DUMP\", i))\n"
    "                        if rec(nread, lst[:i] + tuple(((\"B\", t[1] - 3) if isinstance(t, tuple) else t) for t in lst[i + 3:]), m, True, 0, cr):\n"
    "                            return True\n"
    "                        ops.pop()\n"
    "                    break\n"
    "                if not isinstance(lst[i], tuple) and lst[i] != 0:\n"
    "                    break\n"
    "        if m < MCAP:\n            for i in range(L - 2):")
# replay with dumped triples
rep("        Lf = lapc.replay(list(R.t), cut, tok)", "        Lf = replay3(list(R.t), cut, tok)")
rep("def origins(hs, gz):",
    "def replay3(t, o, ops):\n"
    "    \"\"\"as lapc.replay, with DUMP: the zone in front of the list holds nd dumped triples, then m stored triples\"\"\"\n"
    "    R = lapc.Lift(t)\n"
    "    m = 0; nd = 0\n"
    "    front = o + 1\n"
    "    for op in ops:\n"
    "        if op[0] == \"ADD\":\n"
    "            j = op[1]\n"
    "            pos = front - 1\n"
    "            c = R.code(pos)\n"
    "            if c == 0:\n"
    "                front -= 1\n"
    "            else:\n"
    "                for _ in range(nd + m - j):\n"
    "                    R.jump_right(pos)\n"
    "                    pos += 3\n"
    "                front -= 1\n"
    "                m -= j\n"
    "        elif op[0] == \"RJUMP\":\n"
    "            R.jump_right(front + 3 * (nd + m) + op[1])\n"
    "        elif op[0] == \"LJUMP\":\n"
    "            R.jump_left(front + 3 * (nd + m) + op[1])\n"
    "        elif op[0] == \"STORE\" or op[0] == \"DUMP\":\n"
    "            i = op[1]\n"
    "            for q in range(i - 1, -1, -1):\n"
    "                R.jump_right(front + 3 * (nd + m) + q)\n"
    "            if op[0] == \"STORE\":\n"
    "                m += 1\n"
    "            else:\n"
    "                nd += 1\n"
    "    R.sweep()\n"
    "    return R\n\n\n"
    "def origins(hs, gz):")
rep("def origins(hs, gz):\n    \"\"\"hs, gz: letters in reading order.  Returns the reading indices from which a lap is found and replayed.\"\"\"\n    a = len(hs)",
    "def origins(hs, gz, only=None):\n    \"\"\"hs, gz: letters in reading order.  Returns the reading indices from which a lap is found and replayed.\"\"\"\n    a = len(hs)")
rep("    for k0 in range(a):\n        letters = [(hs[(k0 + i) % a], gz[(k0 + i) % a]) for i in range(a)]",
    "    for k0 in (range(a) if only is None else only):\n        letters = [(hs[(k0 + i) % a], gz[(k0 + i) % a]) for i in range(a)]")
open(W + "lapc3.py", "w", encoding="utf-8").write(s)
print("written lapc3.py")
