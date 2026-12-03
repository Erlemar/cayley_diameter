W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "alt_ring_check2.py", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:100])
    s = s.replace(old, new)
rep("usage: alt_ring_check2.py a [seconds per line=20] [workers=6] [maxoff=3]\"\"\"", "alt_ring_check3: also the WIDE lines of width 5: when the right-mover before the block has need 1, it jumps over the\nblock once more (one move, the budget of the line is one less) and the line is cut before it.\nusage: alt_ring_check3.py a [seconds per line=20] [workers=6] [maxoff=4]\"\"\"")
rep("MAXOFF = int(sys.argv[4]) if len(sys.argv) > 4 else 3", "MAXOFF = int(sys.argv[4]) if len(sys.argv) > 4 else 4")
rep("                base = (s + 4) % n\n                rk = [(y[(base + i) % n] - base) % n for i in range(n)]\n                if max(abs(rk[i] - i) for i in range(n)) >= n // 2:\n                    continue\n",
    "                base = (s + 4) % n\n                rk = [(y[(base + i) % n] - base) % n for i in range(n)]\n                bud = budget\n                if max(abs(rk[i] - i) for i in range(n)) >= n // 2:\n                    # wide line: the right-mover at s jumps over the block once more\n                    y2 = list(y)\n                    t0, t1, t2, t3 = y2[s % n], y2[(s + 1) % n], y2[(s + 2) % n], y2[(s + 3) % n]\n                    y2[s % n], y2[(s + 1) % n], y2[(s + 2) % n], y2[(s + 3) % n] = t1, t2, t3, t0\n                    base = (s + 3) % n\n                    rk = [(y2[(base + i) % n] - base) % n for i in range(n)]\n                    bud = budget - 1\n                    if max(abs(rk[i] - i) for i in range(n)) >= n // 2:\n                        continue\n")
rep("\",\".join(map(str, rk)), str(budget)]", "\",\".join(map(str, rk)), str(bud)]")
open(W + "alt_ring_check3.py", "w", encoding="utf-8").write(s)
print("written alt_ring_check3.py")
