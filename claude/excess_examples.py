"""Examples of elements with a given excess k at deficit E, from a hist2 file (column 5 = Lehmer rank of an example).
usage: excess_examples.py hist2_nN.txt E k"""
import sys
path, E0, k0 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
n = None
out = []
for line in open(path, encoding="utf-8"):
    if line.startswith("#"):
        if "n=" in line and n is None:
            n = int(line.split("n=")[1].split()[0])
        continue
    p = list(map(int, line.split()))
    b, e, d, c = p[:4]
    ex = p[4] if len(p) > 4 else -1
    a = n - b
    X = n * n // 4
    L = a * b - e
    if X - L != E0:
        continue
    W = 3 * d - L
    k = (W - 2 * (L % 3)) // 6
    if k == k0:
        out.append((b, e, d, c, ex))
fact = [1] * 25
for i in range(1, 25):
    fact[i] = fact[i - 1] * i
def unrank(r, n):
    items = list(range(n)); arr = []
    for i in range(n):
        f = fact[n - 1 - i]; q = r // f; r %= f
        arr.append(items.pop(q))
    return arr
for b, e, d, c, ex in out:
    arr = unrank(ex, n) if ex >= 0 else None
    print("b=%d e=%d d=%d count=%d example=%s" % (b, e, d, c, ",".join(map(str, arr)) if arr else "?"))
