"""Exact standalone costs of periodic tight words on the thin line of width 4 (clean start with 3 finished
left-movers): cost of P^k for growing k, to estimate the rate of each period.
usage: rate_scan.py maxperiod maxlen [timeout]"""
import sys, subprocess, itertools
from concurrent.futures import ThreadPoolExecutor
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
maxper, maxlen = int(sys.argv[1]), int(sys.argv[2]); TO = int(sys.argv[3]) if len(sys.argv) > 3 else 120


def ok_cyclic(word):
    L = len(word)
    for k in range(L):
        h, g = word[k] // 3 + 1, word[k] % 3
        hp = word[k - 1] // 3 + 1
        if not (g <= hp <= g + h):
            return False
    # block-free: no three in a row with g = 0 and equal h (cyclically, for the repeated word)
    ww = word * 3
    for k in range(2, len(ww)):
        a, b_, c = ww[k - 2], ww[k - 1], ww[k]
        if b_ % 3 == 0 and c % 3 == 0 and a // 3 == b_ // 3 == c // 3:
            return False
    return True


def primitive(word):
    L = len(word)
    for d in range(1, L):
        if L % d == 0 and word == word[:d] * (L // d):
            return False
    return True


def canon(word):
    return min(word[k:] + word[:k] for k in range(len(word)))


def cost(digits):
    try:
        out = subprocess.run([W + "segcost2.exe", "one", "3", str(int(digits[-1]) // 3 + 1), "0", digits], capture_output=True, text=True, timeout=TO).stdout
    except subprocess.TimeoutExpired:
        return None
    if "least number of moves" not in out:
        return None
    return int(out.split("least number of moves ")[1].split(",")[0])


jobs = []
seen = set()
for per in range(1, maxper + 1):
    for word in itertools.product(range(6), repeat=per):
        if not ok_cyclic(word) or not primitive(word):
            continue
        c = canon(word)
        if c in seen:
            continue
        seen.add(c)
        # every rotation is a different standalone word; take the canonical one and one more rotation set later
        jobs.append(c)


def run(word):
    per = len(word); res = []
    k = 1
    while per * k <= maxlen:
        d = "".join(map(str, word)) * k
        res.append((k, cost(d)))
        k += 1
    return word, res


with ThreadPoolExecutor(max_workers=8) as ex:
    for word, res in ex.map(run, jobs):
        per = len(word)
        vals = [(k, c) for k, c in res if c is not None]
        if len(vals) >= 2:
            (k1, c1), (k2, c2) = vals[-2], vals[-1]
            rate = (c2 - c1) / ((k2 - k1) * per)
        else:
            rate = float("nan")
        sh = sum(1 for x in word if x >= 3)
        print("%-8s h2 %d of %d  costs %s  excess 3c-4len %s  last rate %.3f" % ("".join(map(str, word)), sh, per, " ".join("-" if c is None else str(c) for k, c in res),
              " ".join("-" if c is None else str(3 * c - 4 * per * k) for k, c in res), rate), flush=True)
