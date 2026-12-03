"""Soundness check of the engine with open pairs: for random tight words, the least number of moves found by the
engine (cost mode, monotone moves only: no table of local rearrangements) is compared with the exact monotone
optimum of the line (segcost4).  The engine must never be below the exact value.
usage: dirt_check.py count seed [minlen=5] [maxlen=8] [dirt=1] [gmax2=3]"""
import sys, random, subprocess, os
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
count = int(sys.argv[1]); seed = int(sys.argv[2]); lo = int(sys.argv[3]) if len(sys.argv) > 3 else 5; hi = int(sys.argv[4]) if len(sys.argv) > 4 else 8
DIRT = sys.argv[5] if len(sys.argv) > 5 else "1"; GM2 = sys.argv[6] if len(sys.argv) > 6 else "3"
rng = random.Random(seed)


def tight_word(n):
    while True:
        w = [rng.randrange(6)]
        ok = True
        for i in range(1, n):
            prev = w[-1]; hp = prev // 3 + 1
            cands = [l for l in range(6) if l % 3 <= hp <= l % 3 + l // 3 + 1]
            if len(w) >= 2:
                h1 = w[-2] // 3 + 1; g0 = prev % 3
                cands = [l for l in cands if not (g0 == 0 and hp == h1 and l % 3 == 0 and l // 3 + 1 == hp)]
            if not cands:
                ok = False; break
            w.append(rng.choice(cands))
        if ok:
            return "".join(map(str, w))


env = dict(os.environ); env.pop("PROF_MACRO", None); env.update(PROF_DIRT=DIRT, PROF_GMAX2=GM2, PROF_GCAP="0", OMP_NUM_THREADS="2")
below = 0; equal = 0; above = 0; none_both = 0; engine_only = 0; exact_only = 0; shown = 0
for it in range(count):
    w = tight_word(rng.randint(lo, hi))
    o1 = subprocess.run([W + "segcost4.exe", "one", "3", "2", "0", w], capture_output=True, text=True).stdout.split("\n")[0]
    if "least number of moves" not in o1:
        continue
    ex = int(o1.split("least number of moves ")[1].split(",")[0])
    o2 = subprocess.run([W + "profauto9s.exe", "16", "10"], env=dict(env, PROF_WORD=w), capture_output=True, text=True).stdout
    last = o2.split("after each letter:")[1].split("(gadget")[0].split()[-1]
    en = -1 if last == "-" else int(last)
    if ex < 0 and en < 0: none_both += 1
    elif ex < 0: engine_only += 1; print("   ENGINE SOLVES, EXACT DOES NOT:", w, en)
    elif en < 0: exact_only += 1
    elif en < ex:
        below += 1; print("   ENGINE BELOW EXACT:", w, en, ex)
    elif en == ex: equal += 1
    else:
        above += 1
        if shown < 5:
            shown += 1; print("   engine above exact:", w, en, ex)
print("words %d: equal %d, engine above %d, ENGINE BELOW %d, neither solves %d, only exact solves %d, only engine solves %d" % (count, equal, above, below, none_both, exact_only, engine_only))
