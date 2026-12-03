"""Rings given on stdin (letters h;g in reading order): origins with a replayed lap in the full model lapc3."""
import sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import lapc3
n = 0; ok = 0
for line in sys.stdin:
    line = line.strip()
    if not line:
        continue
    toks = [t for t in line.split() if ";" in t]
    hs = [int(t.split(";")[0]) for t in toks]; gz = [int(t.split(";")[1]) for t in toks]
    good = lapc3.origins(hs, gz)
    n += 1; ok += 1 if good else 0
    print("%s : origins %s" % (" ".join(toks), good))
print("rings %d, with a replayed lap %d" % (n, ok))
