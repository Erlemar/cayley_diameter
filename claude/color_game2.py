"""Colour games in both directions for every lift listed by typed_all.exe, against the measured W.
usage: color_game2.py "p0,p1,..." typed_all_output.txt"""
import sys, collections
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
from color_game import solve

def lift_of(arr, typing):
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    return [p + e[p] - (n if typing[p] == "L" else 0) for p in range(n)]

def games(arr, typing):
    n = len(arr); t = lift_of(arr, typing)
    def T(q):
        return t[q % n] + n * (q // n)
    code = [sum(1 for q in range(p + 1, p + 3 * n) if T(q) < t[p]) for p in range(n)]
    dual = [sum(1 for q in range(p - 3 * n, p) if T(q) > t[p]) for p in range(n)]
    # right-jump world: particles = R, sites = L; valid model only if every L has code 0
    resJ = None
    if all(code[p] == 0 for p in range(n) if typing[p] == "L"):
        col = []; need = []; nl = 0
        for p in range(n):
            if typing[p] == "L":
                nl += 1
            else:
                col.append(nl % 3); need.append(code[p] % 3)
        resJ = solve(col, need)
    resK = None
    if all(dual[p] == 0 for p in range(n) if typing[p] == "R"):
        col = []; need = []; nr = 0
        for p in range(n - 1, -1, -1):
            if typing[p] == "R":
                nr += 1
            else:
                col.append(nr % 3); need.append(dual[p] % 3)
        resK = solve(col, need)
    return resJ, resK

def main():
    arr = [int(v) for v in sys.argv[1].split(",")]
    tab = collections.Counter()
    for line in open(sys.argv[2], encoding="utf-8"):
        p = line.split()
        if not p or not p[-1].startswith("W="):
            continue
        Wv = int(p[-1][2:]); typing = "".join(tk[0] for tk in p[:-1])
        j, k = games(arr, typing)
        best = min(v for v in (j, k) if v is not None) if (j is not None or k is not None) else None
        tab[(best, Wv)] += 1
    for key in sorted(tab, key=str):
        print("min of the two colour games %s, measured W %s : %d lifts" % (key[0], key[1], tab[key]))

if __name__ == "__main__":
    main()
