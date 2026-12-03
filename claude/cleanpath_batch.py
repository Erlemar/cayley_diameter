"""Random tight block-free words: the smallest gadget length (moves between two clean arrangements) with which the
restricted search reaches the exact least number of moves.  usage: cleanpath_batch.py length count seed [Gmax=12]"""
import sys, random, subprocess
from concurrent.futures import ThreadPoolExecutor
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
L, count, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); Gmax = int(sys.argv[4]) if len(sys.argv) > 4 else 12
rng = random.Random(seed)


def rand_word(L):
    while True:
        w = []; hp = rng.choice([1, 2]); hp0 = hp; flag = 0; ok = True
        for k in range(L):
            cands = []
            for l in range(6):
                h, g = l // 3 + 1, l % 3
                if not (g <= hp <= g + h):
                    continue
                if flag and g == 0 and hp == h:
                    continue
                cands.append(l)
            if not cands:
                ok = False; break
            l = rng.choice(cands); h, g = l // 3 + 1, l % 3
            flag = 1 if (g == 0 and hp == h) else 0
            w.append(l); hp = h
        if ok:
            return hp0, "".join(map(str, w))


def run(item):
    hp0, w = item
    try:
        out = subprocess.run([W + "cleanpath.exe", "3", str(hp0), w, str(Gmax), "60000000"], capture_output=True, text=True, timeout=900).stdout.strip()
    except subprocess.TimeoutExpired:
        return w, None, None
    if "exact" not in out:
        return w, None, None
    ex = int(out.split("exact ")[1].split(" ")[0])
    need = None
    for part in out.split("gadgets<=")[1:]:
        g, r = part.split(":")[0], part.split(":")[1].split()[0]
        if int(r) == ex:
            need = int(g) + 1
            break
    return w, ex, need


items = [rand_word(L) for _ in range(count)]
hist = {}
with ThreadPoolExecutor(max_workers=8) as ex:
    for w, e, need in ex.map(run, items):
        key = "unsolved" if e is None or e < 0 else ("more than %d" % (Gmax + 1) if need is None else need)
        hist.setdefault(key, []).append(w)
for k in sorted(hist, key=str):
    print("gadget length %s: %d words, e.g. %s" % (k, len(hist[k]), " ".join(hist[k][:4])), flush=True)
