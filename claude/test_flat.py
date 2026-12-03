"""Flat rings (all gaps 1, or gaps with period 5 and sum 5) in the full ring-level model lapc3, without loan."""
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc3
lapc3.OMAX = 60; lapc3.OMIN = -60; lapc3.SMAX = 1; lapc3.LMAX = 9; lapc3.MCAP = 1; lapc3.CMAX = 5; lapc3.CINIT = 3; lapc3.KMOV = 3
def test(name, letters):
    hs = [h for h, g in letters]; gz = [g for h, g in letters]
    for patl in (True, False):
        lapc3.PATL = patl
        good = lapc3.origins(hs, gz)
        print("%s: a=%d b=%d, left jumps %s: origins with a replayed lap: %d of %d" % (name, len(hs), sum(gz), "pattern" if patl else "any three", len(good), len(hs)))
test("(1;1)^12", [(1, 1)] * 12)
test("(1;1)^18", [(1, 1)] * 18)
test("(2;1)^18", [(2, 1)] * 18)
test("((1;1)(2;1))^9", [(1, 1), (2, 1)] * 9)
test("((1;1)(1;1)(2;0)(1;2)(2;1))^3", [(1, 1), (1, 1), (2, 0), (1, 2), (2, 1)] * 3)
test("((1;1)(1;1)(2;0)(1;2)(2;1))^6", [(1, 1), (1, 1), (2, 0), (1, 2), (2, 1)] * 6)
