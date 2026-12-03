import sys, collections
def runs(w):
    n = len(w)
    # rotate so that w starts at a run boundary
    k = 0
    while k < n and w[k] == w[k - 1]:
        k += 1
    if k == n:
        return [(w[0], n)]
    w = w[k:] + w[:k]
    out = []; i = 0
    while i < n:
        j = i
        while j < n and w[j] == w[i]:
            j += 1
        out.append((w[i], j - i)); i = j
    return out
for fn in sys.argv[1:]:
    rows = []
    for line in open(fn, encoding="utf-8"):
        parts = line.split()
        if len(parts) >= 3 and parts[1].startswith("T="):
            rows.append((parts[0], int(parts[2][2:])))
    wmin = min(r[1] for r in rows)
    tab = collections.Counter()
    for w, Wv in rows:
        rr = runs(w)
        mL = max([c for t, c in rr if t == "L"]); mR = max([c for t, c in rr if t == "R"])
        tab[(min(mL, 4), min(mR, 4), Wv - wmin)] += 1
    print(fn.split("/")[-1], "Wmin", wmin)
    for k in sorted(tab):
        print("   maxLrun %d%s maxRrun %d%s excess %d : %d" % (k[0], "+" if k[0] == 4 else "", k[1], "+" if k[1] == 4 else "", k[2], tab[k]))
