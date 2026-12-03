"""Closing tests for rings with one left-mover in every gap (letters (1;1), (2;1)), b = a = 1 mod 3.

Reads the kept functions of the clean-state search (dump of profauto5 with tags and at least five letters) and, for
every closing part (needs of R_(q+1..q+4), offset of lambda*, need of rho*), tests every function with tag 2:
is there a clean state from which the closing part can be finished within the credit?
A function passes when  3 M <= credit + 20  for some state, M = exact least number of monotone moves of the explicit
line (seam_lib.build_line), 20 = credit of the five right-typed tokens of the closing part.
usage: seam_test.py dumpfile [maxprofiles=60] [outfile]"""
import sys, subprocess, itertools, json
from concurrent.futures import ThreadPoolExecutor
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
sys.path.insert(0, W)
import seam_lib
dump = sys.argv[1]; MAXP = int(sys.argv[2]) if len(sys.argv) > 2 else 60
funcs = []
for line in open(dump, encoding="utf-8"):
    parts = line.split()
    tag = int(parts[0]); ctx = "" if parts[1] == "-" else parts[1]; depth = int(parts[2])
    prof = []
    for e in parts[3:]:
        pstr, v = e.split(":")
        prof.append(([] if pstr == "-" else [int(c) for c in pstr], int(v)))
    funcs.append((tag, ctx, depth, prof))
sel = [f for f in funcs if f[0] == 2 and len(f[1]) >= 5]
print("functions %d, with tag 2 and at least five letters: %d" % (len(funcs), len(sel)), flush=True)
cache = {}


def line_moves(hs_close, off, hrho, rows, tmax):
    key = (hs_close, off, hrho, tuple(rows))
    if key in cache and cache[key][1] >= tmax:
        return cache[key][0]
    res = seam_lib.build_line(hs_close, off, hrho, rows)
    if res is None:
        return None
    rk = res[0]
    out = subprocess.run([W + "segcost2.exe", "line", ",".join(map(str, rk)), str(tmax)], capture_output=True, text=True).stdout
    M = int(out.split()[0].split("=")[1])
    cache[key] = (M, tmax)
    return M


def test(job):
    hs_close, off, hrho, fi = job
    tag, ctx, depth, prof = sel[fi]
    hs = [1 if c == "1" else 2 for c in ctx]
    best = None
    for p, v in sorted(prof, key=lambda t: -t[1])[:MAXP]:
        r = len(p)
        rows = [(hs[k], p[k]) for k in range(r)] + [(hs[k], 4 - hs[k]) for k in range(r, len(hs))]
        tmax = (v + 20) // 3
        M = line_moves(hs_close, off, hrho, rows, tmax)
        if M is not None and M >= 0 and 3 * M <= v + 20:
            return (job, True, v + 20 - 3 * M)
    return (job, False, None)


jobs = [(hc, off, hrho, fi) for hc in itertools.product((1, 2), repeat=4) for off in (1, 2) for hrho in (1, 2) for fi in range(len(sel))]
res = {}
with ThreadPoolExecutor(max_workers=8) as ex:
    for job, ok, slack in ex.map(test, jobs):
        res.setdefault(job[:3], []).append((job[3], ok, slack))
table = {}
for key in sorted(res):
    lst = res[key]; bad = [sel[fi][1] for fi, ok, s in lst if not ok]
    table["%s off %d hrho %d" % ("".join(map(str, key[0])), key[1], key[2])] = bad
    print("closing needs %s offset %d need of rho* %d: functions passed %d of %d; failing contexts: %s" % ("".join(map(str, key[0])), key[1], key[2], len(lst) - len(bad), len(lst), " ".join(sorted(set(bad))[:12]) + (" ..." if len(set(bad)) > 12 else "")), flush=True)
if len(sys.argv) > 3:
    json.dump(table, open(sys.argv[3], "w", encoding="utf-8"))
