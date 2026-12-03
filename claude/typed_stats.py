import sys, collections
fn = sys.argv[1]; lo, hi = int(sys.argv[2]), int(sys.argv[3])   # interior = positions lo..hi-1
rows = []
for line in open(fn, encoding="utf-8"):
    p = line.split()
    if not p or not p[-1].startswith("W="):
        continue
    rows.append(("".join(t[0] for t in p[:-1]), int(p[-1][2:])))
wmin = min(r[1] for r in rows)
by = collections.defaultdict(lambda: [0, 0])
for w, Wv in rows:
    by[w[lo:hi]][0 if Wv == wmin else 1] += 1
print("interior word : typings with W=%d / with more" % wmin)
for k in sorted(by):
    print("  ", k, by[k])
# exterior dependence for the all-L interior and for the worst interior
ext = collections.defaultdict(lambda: [0, 0])
for w, Wv in rows:
    ext[(w[lo:hi], w[hi + 2:hi + 5])][0 if Wv == wmin else 1] += 1
print("by (interior, three tokens after the second swap):")
for k in sorted(ext):
    if ext[k][1]:
        print("  ", k, ext[k])
