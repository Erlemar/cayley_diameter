"""Longest cyclic run of failing origins, from the verbose output of seamlap.exe.
usage: badruns.py a  (reads stdin)"""
import sys, collections
a = int(sys.argv[1])
hist = collections.Counter(); worst = None
for line in sys.stdin:
    if not line.startswith("ring ") or "failing:" not in line:
        continue
    part = line.split("failing:")[1].split("::")[0]
    bad = set(int(x) for x in part.split())
    best = 0
    for s in range(a):
        if s in bad:
            k = 0
            while k < a and (s + k) % a in bad:
                k += 1
            best = max(best, k)
    hist[best] += 1
    if worst is None or best > worst[0]:
        worst = (best, line.strip()[:160])
print("longest run of failing origins -> rings:", dict(sorted(hist.items())))
print("worst:", worst)
