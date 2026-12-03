"""Which cyclic words over {1,2} avoid every universal seam?
Input: output of lapdfa (lines 'gap 1 family, seam (last LS | first LU): N universal of M: sig|u sig|u ...').
A seam sig|u forbids the cyclic factor sig+u (reading order).  Builds the de Bruijn graph of the words that
contain no forbidden factor and lists its cycles (the periodic words that avoid all seams).
usage: seam_cover.py file [maxlen_of_factor]"""
import sys, itertools
maxf = int(sys.argv[2]) if len(sys.argv) > 2 else 10
forb = set()
for line in open(sys.argv[1], encoding="utf-8"):
    if ":" not in line:
        continue
    parts = line.strip().split(":")
    for tok in parts[-1].split():
        if "|" in tok:
            sig, u = tok.split("|")
            f = sig + u
            if len(f) <= maxf:
                forb.add(f)
# keep minimal factors only
forb = sorted(forb, key=len)
minimal = []
for f in forb:
    if not any(m in f for m in minimal):
        minimal.append(f)
print("universal seam factors: %d, minimal ones: %d, longest %d" % (len(forb), len(minimal), max(len(f) for f in minimal)))
print("minimal factors:", " ".join(minimal[:60]))
L = max(len(f) for f in minimal)
def ok(w):
    return not any(m in w for m in minimal)
nodes = ["".join(t) for t in itertools.product("12", repeat=L - 1)]
nodes = [v for v in nodes if ok(v)]
ns = set(nodes)
succ = {v: [v[1:] + c for c in "12" if ok(v + c) and (v[1:] + c) in ns] for v in nodes}
# remove nodes that cannot lie on a cycle (iteratively remove nodes without successors or predecessors)
changed = True
alive = set(nodes)
while changed:
    changed = False
    pred = {v: 0 for v in alive}
    for v in alive:
        for u in succ[v]:
            if u in alive:
                pred[u] += 1
    for v in list(alive):
        if pred[v] == 0 or not any(u in alive for u in succ[v]):
            alive.discard(v); changed = True
print("nodes of the avoiding graph: %d, on cycles or between cycles: %d" % (len(nodes), len(alive)))
# enumerate the periodic words (necklaces) of period <= 12 that avoid all factors cyclically
def necklaces(n):
    seen = set()
    for t in itertools.product("12", repeat=n):
        w = "".join(t)
        if min(w[i:] + w[:i] for i in range(n)) != w:
            continue
        if any(n % d == 0 and w == w[:d] * (n // d) for d in range(1, n)):
            continue
        yield w
found = []
for n in range(1, 15):
    for w in necklaces(n):
        big = w * (2 * L // n + 3)
        if ok(big):
            found.append(w)
print("primitive periodic words avoiding all seams (period <= 14):", found)
