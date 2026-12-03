"""Seam patterns of failing origins.  Input: lines "O ok o : h;g h;g ..." (right-movers going right; origin o is
handled first, the right-mover o+1 is the wall and is handled last).  Prints, for the failing origins, the letters
around the seam: ... o-1, o | o+1, o+2 ...    usage: seam_stats.py file"""
import sys, collections
fail = collections.Counter(); allc = collections.Counter()
for line in open(sys.argv[1], encoding="utf-8"):
    if not line.startswith("O "):
        continue
    head, body = line.split(":")
    _, ok, o = head.split()
    ok = int(ok); o = int(o)
    cars = [tuple(int(x) for x in t.split(";")) for t in body.split()]
    a = len(cars)
    key = (cars[(o - 1) % a], cars[o], cars[(o + 1) % a], cars[(o + 2) % a])
    allc[key] += 1
    if not ok:
        fail[key] += 1
print("failing origins: %d of %d" % (sum(fail.values()), sum(allc.values())))
print("seam (o-1, o | o+1, o+2) as h;g  ->  failures / occurrences")
for key, c in sorted(fail.items(), key=lambda kv: -kv[1]):
    print("   %s %s | %s %s   %d / %d" % ("%d;%d" % key[0], "%d;%d" % key[1], "%d;%d" % key[2], "%d;%d" % key[3], c, allc[key]))
