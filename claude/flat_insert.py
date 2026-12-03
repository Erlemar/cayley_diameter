"""Is a flat row transparent?  Random tight block-free words w; insert the letter (1;1) at a place where the word
stays tight; compare the exact least numbers of moves (clean start, three finished left-movers).
usage: flat_insert.py length count seed"""
import sys, random, subprocess
from concurrent.futures import ThreadPoolExecutor
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
L, count, seed = map(int, sys.argv[1:4]); rng = random.Random(seed)


def is_tight(w):
    for k in range(1, len(w)):
        h, g = w[k] // 3 + 1, w[k] % 3; hp = w[k - 1] // 3 + 1
        if not (g <= hp <= g + h):
            return False
        if k >= 2 and w[k - 1] % 3 == 0 and (w[k - 1] // 3) == (w[k - 2] // 3) and g == 0 and (w[k] // 3) == (w[k - 1] // 3):
            return False
    return True


def rand_word(L):
    while True:
        w = [rng.choice([0, 1, 1, 1, 2, 3, 4, 5]) for _ in range(L)]
        if w[0] % 3 <= 1 and is_tight(w):      # first letter after a need-1 predecessor
            return w


def cost(w):
    d = "".join(map(str, w))
    try:
        out = subprocess.run([W + "segcost2.exe", "one", "3", "1", "0", d], capture_output=True, text=True, timeout=300).stdout
    except subprocess.TimeoutExpired:
        return None
    if "least number of moves" not in out:
        return None
    return int(out.split("least number of moves ")[1].split(",")[0])


jobs = []
for _ in range(count):
    w = rand_word(L)
    RUN = int(sys.argv[4]) if len(sys.argv) > 4 else 0      # insert only inside a run of at least RUN letters (1;1)
    def runlen(j):
        x = j; y = j
        while x > 0 and w[x - 1] == 1:
            x -= 1
        while y < len(w) and w[y] == 1:
            y += 1
        return y - x
    pos = [j for j in range(0, L + 1) if is_tight(w[:j] + [1] + w[j:]) and runlen(j) >= RUN]
    if not pos:
        continue
    j = rng.choice(pos)
    jobs.append((w, j))


def run(job):
    w, j = job
    return job, cost(w), cost(w[:j] + [1] + w[j:])


hist = {}; shown = 0
with ThreadPoolExecutor(max_workers=8) as ex:
    for (w, j), c0, c1 in ex.map(run, jobs):
        if c0 is None or c1 is None:
            key = "undecided"
        elif c0 < 0 and c1 < 0:
            key = "both without a solution"
        elif c0 < 0:
            key = "only the longer word has a solution"
        elif c1 < 0:
            key = "only the shorter word has a solution"
        else:
            key = "difference %+d" % (c1 - c0)
            if c1 - c0 > 1 and shown < 6:
                shown += 1; print("   more than 1: word %s cost %d, with (1;1) at place %d cost %d" % ("".join(map(str, w)), c0, j, c1))
        hist[key] = hist.get(key, 0) + 1
print("length %d: %s" % (L, "; ".join("%s: %d" % kv for kv in sorted(hist.items()))))
