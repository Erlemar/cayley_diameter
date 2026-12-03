# Closed words of mean exactly NUM/DEN in a window graph with a verified potential.
# Edge of a window w (N digits): from w[:N-1] to w[1:], cost DEN * (last digit mod 3) - NUM; the certificate says
# H[to] - H[from] >= cost on every edge.  A closed walk has mean NUM/DEN iff all its edges are tight (equality).
# Prints the tight edges that survive the removal of vertices without a tight edge in or out (they lie on cycles
# or between cycles), and the cyclic words of the strongly connected parts when these are simple cycles.
# usage: python3 tight_cycles.py windows potential N NUM DEN
import sys, collections
W, P, N, NUM, DEN = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
H = {}
with open(P, encoding="utf-8") as f:
    for line in f:
        a = line.split()
        if len(a) == 2: H[a[0]] = int(a[1])
tight = []; total = 0; viol = 0
with open(W, encoding="utf-8") as f:
    for line in f:
        w = line.strip()
        if len(w) != N: continue
        total += 1
        a, b = w[:-1], w[1:]
        d = H.get(b, 0) - H.get(a, 0) - (DEN * (int(w[-1]) % 3) - NUM)
        if d < 0: viol += 1
        if d == 0: tight.append((a, b))
print("windows %d, violated %d, tight %d" % (total, viol, len(tight)))
out = collections.defaultdict(set); inn = collections.defaultdict(set)
for a, b in tight: out[a].add(b); inn[b].add(a)
verts = set(out) | set(inn)
stack = [v for v in verts if not out.get(v) or not inn.get(v)]
dead = set()
while stack:
    v = stack.pop()
    if v in dead: continue
    dead.add(v)
    for b in out.pop(v, ()):
        inn[b].discard(v)
        if not inn[b] and b not in dead: stack.append(b)
    for a in inn.pop(v, ()):
        out[a].discard(v)
        if not out[a] and a not in dead: stack.append(a)
live = [v for v in verts if v not in dead]
ne = sum(len(out[v]) for v in live)
print("after pruning: vertices %d, tight edges %d" % (len(live), ne))
# every surviving vertex has a tight edge in and out; list the cyclic words when out-degree is one everywhere
simple = all(len(out[v]) == 1 and len(inn[v]) == 1 for v in live)
print("all surviving vertices have exactly one tight edge in and one out: %s" % ("yes" if simple else "no"))
seen = set(); cycles = []
if simple:
    for v in live:
        if v in seen: continue
        cyc = []; x = v
        while x not in seen:
            seen.add(x); cyc.append(x); x = next(iter(out[x]))
        word = "".join(u[-1] for u in cyc)
        # primitive period, least rotation
        n = len(word); per = n
        for p in range(1, n + 1):
            if n % p == 0 and word == word[:p] * (n // p): per = p; break
        base = word[:per]; base = min(base[i:] + base[:i] for i in range(per))
        cycles.append((base, n))
    for base, n in sorted(set(cycles)): print("closed word of mean %d/%d: period %s (cycle length %d)" % (NUM, DEN, base, n))
else:
    deg = collections.Counter(len(out[v]) for v in live)
    print("out-degrees of the surviving vertices:", dict(deg))
    for v in sorted(live)[:20]: print("  ", v, "->", " ".join(sorted(out[v])))
