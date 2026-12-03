"""Which rings give the least credit for the state "1-" in front of the seam 311130 with context 0125?
Ring letters (left to right): pivot 2, seam letters 311130, context 0125, then a free word X of 1 .. LMAX letters.
Conditions: cyclically tight (g_prev <= h <= g_prev + h_prev at every letter) and b = 1 mod 3.
The reading runs from the right end of the line to the seam, so the engine reads reverse(X), then 5, 2, 1, 0.
For every ring the engine's single-word game (PROF_WORD, corrected switches) gives the credit of every state after the
last letter; the script reports the credit of the state "1-" (one row, progress 1, not truncated).
usage: min_credit_search.py LMAX workers out.txt"""
import sys, os, subprocess, itertools, tempfile
from concurrent.futures import ThreadPoolExecutor
LMAX, NW, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
H = lambda d: d // 3 + 1
G = lambda d: d % 3
HEAD = [2, 3, 1, 1, 1, 3, 0, 0, 1, 2, 5]
def tight(ring):
    a = len(ring)
    return all(G(ring[i - 1]) <= H(ring[i]) <= G(ring[i - 1]) + H(ring[i - 1]) for i in range(a))
cands = []
for L in range(1, LMAX + 1):
    for X in itertools.product(range(6), repeat=L):
        ring = HEAD + list(X)
        if sum(G(d) for d in ring) % 3 != 1 or not tight(ring): continue
        cands.append(ring)
print("candidate rings: %d" % len(cands)); sys.stdout.flush()
ENV = dict(os.environ, PROF_BACKSUB="0", PROF_MINDEP="0", PROF_MACRO="/home/and-l/macro_table.txt", PROF_VLOAN="30", PROF_GCAP="0", PROF_GMAX2="4", PROF_DIRT="2", PROF_ALPHA="63", PROF_BLOCKS="1", PROF_FRONTSAFE="1")
def run(ring):
    word = "".join(str(d) for d in reversed(ring[7:]))      # R_(a-1), ..., R_7
    fd, tmp = tempfile.mkstemp(prefix="wd_", dir="/dev/shm"); os.close(fd)
    env = dict(ENV, PROF_WORD=word, PROF_WDUMP=tmp)
    r = subprocess.run(["/home/and-l/profauto10b", "14", "10", "4", "30", "4"], env=env, capture_output=True, text=True)
    last = ""
    try:
        with open(tmp, encoding="utf-8") as f:
            for line in f: last = line
    finally:
        os.remove(tmp)
    c1 = None; best = None; ctx = ""
    toks = last.split()
    if len(toks) >= 3:
        ctx = toks[1]
        for t in toks[3:]:
            if ":" not in t or t[0] in "VW": continue
            k, v = t.rsplit(":", 1)
            try: v = int(v)
            except ValueError: continue
            best = v if best is None else max(best, v)
            if k == "1-": c1 = v
    return ("".join(map(str, ring)), word, ctx, c1, best, "EMPTY" in r.stdout)
with ThreadPoolExecutor(NW) as ex: res = list(ex.map(run, cands))
res.sort(key=lambda x: (x[3] is None, x[3] if x[3] is not None else 99, len(x[0]), x[0]))
with open(OUT, "w", encoding="utf-8", newline="\n") as f:
    f.write("ring word_read context credit_of_state_1- best_credit empty\n")
    for x in res: f.write("%s %s %s %s %s %s\n" % x)
import collections
cnt = collections.Counter(x[3] for x in res)
print("credit of the state 1- : number of rings: %s" % sorted(cnt.items(), key=lambda kv: (kv[0] is None, kv[0] if kv[0] is not None else 0)))
for x in res[:12]: print("ring %s read %s context %s credit(1-) %s best %s%s" % (x[0], x[1], x[2], x[3], x[4], " EMPTY" if x[5] else ""))
