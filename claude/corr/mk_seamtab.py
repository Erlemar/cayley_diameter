"""Tables for the compiled covering (cover15.cpp): the seams of every 10-letter window of the round 0 list and the
failing contexts of every seam, exactly as cover_ctx_b.py computes them.
usage: mk_seamtab.py faillist allowed10 T seamtab.txt seamfail.txt
seamtab.txt : one line per 10-letter window with at least one tested seam: w10 K id K id ...
              (a window that is absent has no tested seam, so its place is bad)
seamfail.txt: one line per seam id: id c1 c2 ...   (a seam with the empty context among its failures never passes
              and is left out of both files)"""
import sys, os
sys.path.insert(0, "/home/and-l/")
import seam_lib4
FAIL, ALLOWED, T, OUT1, OUT2 = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
seam_lib4.T = T; GUARD = 2; MAXK = int(os.environ.get("COVER_MAXK", "6"))
fail = {}
for line in open(FAIL, encoding="utf-8"):
    if ":" not in line: continue
    left, right = line.split(":")
    f = left.split()
    if len(f) < 8: continue
    key = (int(f[0]), int(f[1]), int(f[2]), f[3], int(f[4]), int(f[7]))
    fail[key] = sorted(set("" if c[:-1] == "-" else c[:-1] for c in right.split()))
def H(l): return l // 3 + 1
def G(l): return l % 3
ids = {}; nwin = 0; nrow = 0; never = 0
with open(OUT1, "w", encoding="utf-8", newline="\n") as f1:
    for line in open(ALLOWED, encoding="utf-8"):
        w10 = line.strip()
        if len(w10) != 10: continue
        nwin += 1
        let = [int(c) for c in w10]
        ga = G(let[0]); ha = H(let[0]); hq, gq = H(let[1]), G(let[1])
        rest = [(H(x), G(x)) for x in let[2:]]
        row = []
        for off in range(T):
            reg = seam_lib4.closing_region(ga, hq, gq, rest, off, maxK=MAXK, ha=ha)
            if reg is None or reg["K"] + GUARD > len(rest): continue
            K = reg["K"] + GUARD; wide = 1 if reg["wide"] else 0
            key = (ga, hq, gq, w10[2:2 + K], off, wide)
            F = fail.get(key)
            if F is None: continue
            if "" in F: never += 1; continue
            if key not in ids: ids[key] = len(ids)
            row.append("%d %d" % (K, ids[key]))
        if row: f1.write(w10 + " " + " ".join(row) + "\n"); nrow += 1
with open(OUT2, "w", encoding="utf-8", newline="\n") as f2:
    for key, i in sorted(ids.items(), key=lambda x: x[1]):
        F = fail[key]
        f2.write("%d %s\n" % (i, " ".join(F) if F else "="))      # "=": no failing context at all (universal seam)
print("windows %d, with a usable seam %d, seams used %d, seam uses dropped for an empty failing context %d" % (nwin, nrow, len(ids), never))
