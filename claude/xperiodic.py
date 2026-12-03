"""Periodic rings P^k on the automaton of lapxdfa3 (dump): for every rotation of P the sequence of states after
P, P^2, ... is eventually periodic, so acceptance of P^k is decided for all k.
usage: xperiodic.py dumpfile "h;g h;g ..." [kmax=400] [BMOD=0]"""
import struct
import sys
import numpy as np
path = sys.argv[1]
H = [1, 1, 1, 2, 2, 2]; G = [0, 1, 2, 0, 1, 2]
word = []
for tok in sys.argv[2].split():
    h, g = tok.split(";"); word.append((int(h) - 1) * 3 + int(g))
kmax = int(sys.argv[3]) if len(sys.argv) > 3 else 400
BMOD = int(sys.argv[4]) if len(sys.argv) > 4 else 0
NOPAR = len(sys.argv) > 5 and sys.argv[5] == "noparity"      # automata without a parity condition (lapcdfa)
with open(path, "rb") as f:
    nd, NC, plain, q0 = struct.unpack("4i", f.read(16))
    rec = np.frombuffer(f.read(nd * 36), dtype=np.int32).reshape(nd, 9)
    par = rec[:, 0]; tr = rec[:, 3:9]
    acc = np.frombuffer(f.read(NC * nd), dtype=np.uint8).reshape(NC, nd)
    ng = struct.unpack("i", f.read(4))[0]
    gad = {}
    for _ in range(ng):
        k0 = struct.unpack("i", f.read(4))[0]
        pp = struct.unpack("8i", f.read(32))
        cnt = struct.unpack("i", f.read(4))[0]
        v = [struct.unpack("2i", f.read(8)) for _ in range(cnt)]
        gad[tuple(pp[:k0])] = v
p = len(word)
gsum = sum(G[c] for c in word); hsum = sum((H[c] - BMOD) % 3 for c in word)
print("period %d, left-movers per period %d, sum of h per period %d" % (p, gsum, hsum))
def run(q, letters):
    for c in letters:
        if q < 0:
            return -1
        q = int(tr[q, c])
    return q
good_k = {}
for r in range(p):
    rot = word[r:] + word[:r]
    inf = rot * 8
    # starts: (state after the first p*2 letters, class); the loans use a prefix of at most 5 letters
    base = 2 * p if 2 * p >= 6 else 6 * p
    starts = []
    q = run(q0, inf[:base])
    if q >= 0:
        starts.append((q, plain))
    for k0 in range(1, 6):
        for (qs, cls) in gad.get(tuple(inf[:k0]), []):
            q = run(qs, inf[k0:base])
            if q >= 0:
                starts.append((q, cls))
    starts = sorted(set(starts))
    seen = {}; k = base // p; vec = tuple(starts); accs = {}
    while k <= kmax:
        accs[k] = any(par[q] == 0 and acc[cls, q] for q, cls in vec)
        if vec in seen:
            break
        seen[vec] = k
        vec = tuple(sorted(set((run(q, rot), cls) for q, cls in vec if run(q, rot) >= 0)))
        k += 1
    first = seen.get(vec, None)
    per = (k - first) if first is not None else None
    ks = [kk for kk in sorted(accs) if (kk * gsum) % 3 == BMOD and (NOPAR or (kk * hsum) % 2 == 0)]
    line = "".join("1" if accs[kk] else "0" for kk in ks)
    print("rotation %d: states periodic from k = %s with period %s; admissible k (3 | b, even sum of h): %s...; accepted: %s" % (r, first, per, ks[:6], line[:60]))
    for kk in ks:
        if accs[kk]:
            good_k.setdefault(kk, []).append(r)
    # extend by periodicity
    good_k.setdefault("periods", []).append((first, per, [kk for kk in ks if kk >= first and accs[kk]], [kk for kk in ks if kk >= first]))
