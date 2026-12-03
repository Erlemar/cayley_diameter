"""Tight block-free words (full alphabet) that contain no universal seam.

Input: seam file written by lapfam.exe (lines "<digits> <LS>", letters (h-1)*3+g, reading order).
Builds the graph of the tight block-free words of length L-1 (L = longest seam factor) that contain no seam
factor, with the edges whose word of length L contains none either; reduces it to the part on bi-infinite paths;
reports the strongly connected components, their sizes, and the growth rate (largest eigenvalue, by power
iteration) of the avoiding words compared with all tight block-free words.
usage: seam_cover3.py seamfile"""
import sys
from collections import defaultdict
H = [1, 1, 1, 2, 2, 2]; G = [0, 1, 2, 0, 1, 2]
def tight(prev, cur):
    return G[cur] <= H[prev] <= G[cur] + H[cur]
def blockfree3(a, b, c):
    return not (G[b] == 0 and G[c] == 0 and H[a] == H[b] == H[c])
facts = set()
for line in open(sys.argv[1], encoding="utf-8"):
    p = line.split()
    if p:
        facts.add(p[0])
L = max(len(f) for f in facts)
byl = defaultdict(set)
for f in facts:
    byl[len(f)].add(f)
print("seam factors %d, lengths %s" % (len(facts), {k: len(v) for k, v in sorted(byl.items())}))
def has_seam(w):
    # does the word w (string of digits) contain a seam factor ending at its last letter or anywhere
    n = len(w)
    for l, S in byl.items():
        for i in range(0, n - l + 1):
            if w[i:i + l] in S:
                return True
    return False
def has_seam_suffix(w):
    n = len(w)
    for l, S in byl.items():
        if n >= l and w[n - l:] in S:
            return True
    return False
# all tight block-free words of length L-1 without a seam
words = [""]
for step in range(L - 1):
    nw = []
    for w in words:
        for c in range(6):
            if w and not tight(int(w[-1]), c):
                continue
            if len(w) >= 2 and not blockfree3(int(w[-2]), int(w[-1]), c):
                continue
            x = w + str(c)
            if has_seam_suffix(x):
                continue
            nw.append(x)
    words = nw
print("tight block-free words of length %d without a seam: %d" % (L - 1, len(words)))
ns = set(words)
succ = {}
for w in words:
    out = []
    for c in range(6):
        if not tight(int(w[-1]), c) or not blockfree3(int(w[-2]), int(w[-1]), c):
            continue
        x = w + str(c)
        if has_seam_suffix(x):
            continue
        if x[1:] in ns:
            out.append(x[1:])
    succ[w] = out
alive = set(words); changed = True
while changed:
    changed = False
    indeg = defaultdict(int)
    for v in alive:
        for u in succ[v]:
            if u in alive:
                indeg[u] += 1
    for v in list(alive):
        if indeg[v] == 0 or not any(u in alive for u in succ[v]):
            alive.discard(v); changed = True
print("on bi-infinite paths: %d" % len(alive))
# growth rate by power iteration on the alive graph
if alive:
    vec = {v: 1.0 for v in alive}
    lam = 0
    for it in range(300):
        nv = defaultdict(float)
        for v, x in vec.items():
            for u in succ[v]:
                if u in alive:
                    nv[u] += x
        s = sum(nv.values())
        lam = s / sum(vec.values())
        vec = {v: x / s for v, x in nv.items()}
    print("growth rate of the words without a seam: %.4f" % lam)
# growth rate of all tight block-free words (states: last two letters)
st = {}
for a in range(6):
    for b in range(6):
        if tight(a, b):
            st[(a, b)] = 1.0
lam2 = 0
for it in range(300):
    nv = defaultdict(float)
    for (a, b), x in st.items():
        for c in range(6):
            if tight(b, c) and blockfree3(a, b, c):
                nv[(b, c)] += x
    s = sum(nv.values()); lam2 = s / sum(st.values()); st = {k: v / s for k, v in nv.items()}
print("growth rate of all tight block-free words: %.4f" % lam2)
