"""Rings (h;g tokens) up to rotation; keeps those without an accepted origin in the automaton (xscan).
usage: dedupe_rings.py infile dump outfile"""
import sys, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
seen = {}; 
for line in open(sys.argv[1], encoding="utf-8"):
    toks = tuple(line.split())
    if not toks:
        continue
    key = min(toks[i:] + toks[:i] for i in range(len(toks)))
    seen[key] = 1
rings = sorted(seen, key=lambda r: (len(r), r))
out = subprocess.run([W + "xscan.exe", W + sys.argv[2]], input="\n".join(" ".join(r) for r in rings) + "\n", capture_output=True, text=True).stdout.splitlines()
bad = [r for r, o in zip(rings, out) if o.split(":")[1].strip() == ""]
by = {}
for r in rings:
    by[len(r)] = by.get(len(r), 0) + 1
byb = {}
for r in bad:
    byb[len(r)] = byb.get(len(r), 0) + 1
print("distinct rings by length:", by, " without any accepted origin:", byb)
open(sys.argv[3], "w", encoding="utf-8").write("\n".join(" ".join(r) for r in bad) + "\n")
