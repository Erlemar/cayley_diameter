"""Schedules found by lapc3 for rings with a lone needy right-mover among right-movers of need 0."""
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc3
def show(name, letters, patl):
    lapc3.PATL = patl
    hs = [h for h, g in letters]; gz = [g for h, g in letters]
    a = len(hs); b = sum(gz)
    good = lapc3.origins(hs, gz)
    print("%s: a=%d b=%d (b mod 3 = %d), left jumps %s: origins with a replayed lap %s" % (name, a, b, b % 3, "pattern" if patl else "any three", good))
    if good:
        k0 = good[0]
        lt = [(hs[(k0 + i) % a], gz[(k0 + i) % a]) for i in range(a)]
        ops = lapc3.search(lt, b % 3)
        w1 = 0
        print("   from origin %d: %s" % (k0, " ".join((op[0][0] + ("".join(str(x) for x in op[1:]))) for op in ops)))
for patl in (True, False):
    show("b=2: two (1;1) among (2;1)", [(1, 1)] + [(2, 1)] * 6 + [(1, 1)] + [(2, 1)] * 6, patl)
    show("b=2: one (1;1) among (2;1)", [(1, 1)] + [(2, 1)] * 13, patl)
    show("b=2: three (1;1) among (2;1)", ([(1, 1)] + [(2, 1)] * 4) * 2 + [(1, 1)] + [(2, 1)] * 3, patl)
    show("b=1: two (2;1) among (1;1)", [(2, 1)] + [(1, 1)] * 5 + [(2, 1)] + [(1, 1)] * 6, patl)
    show("b=1: one (2;1) among (1;1)", [(2, 1)] + [(1, 1)] * 12, patl)
