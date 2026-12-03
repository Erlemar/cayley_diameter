"""Random words with overtaking pairs: new engine (single word mode, PROF_CROSS=1) against the exact line cost (segcost2).
usage: cross_check.py length count seed"""
import sys, random, subprocess, os
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
L, count, seed = map(int, sys.argv[1:4]); rng = random.Random(seed)
env = dict(os.environ, PROF_CROSS="1", PROF_BACKSUB="0", PROF_MINDEP="0", PROF_DIRT="2", PROF_DEFER="-1", OMP_NUM_THREADS="2")


def rand_word():
    while True:
        w = []; ncross = 0
        for k in range(L):
            cands = []
            for l in range(6):
                h, g = l // 3 + 1, l % 3
                if w:
                    hp = w[-1] // 3 + 1
                    if g > hp:
                        continue
                    if len(w) >= 2 and w[-1] % 3 == 0 and (w[-1] // 3 + 1) == (w[-2] // 3 + 1) and g == 0 and h == hp:
                        continue
                cands.append(l)
            l = rng.choice(cands)
            if w and (w[-1] // 3 + 1) > l % 3 + l // 3 + 1:
                ncross += 1
            w.append(l)
        if ncross >= 1:
            return "".join(map(str, w)) + "11", ncross


less = same = more = none = 0
for _ in range(count):
    w, nc = rand_word()
    out = subprocess.run([W + "segcost2.exe", "one", "3", "1", "0", w], capture_output=True, text=True, timeout=900).stdout
    if "least number of moves" not in out:
        continue
    ex = int(out.split("least number of moves ")[1].split(",")[0])
    env["PROF_WORD"] = w
    out2 = subprocess.run([W + "profauto10.exe", "14", "10"], capture_output=True, text=True, timeout=900, env=env).stdout
    last = out2.split("letter:")[1].split("(")[0].split()[-1]
    pa = None if last == "-" else int(last)
    if pa is None:
        none += 1; tag = "no clean state"
    elif ex >= 0 and pa < ex:
        less += 1; tag = "ENGINE BELOW EXACT"
    elif pa == ex:
        same += 1; tag = ""
    else:
        more += 1; tag = "above"
    if tag:
        print("%s crossings %d exact %d engine %s  %s" % (w, nc, ex, pa, tag), flush=True)
print("length %d+2: equal %d, engine above %d, engine below (unsound) %d, no clean state %d" % (L, same, more, less, none))
