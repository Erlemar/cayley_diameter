"""Code words of minimal lifts.  For a permutation arr (arr[p] = target of the token at p) list the minimal
binary lifts (or the first few) as cyclic words: R<delta> for a right mover with code K - delta (K = number of
left movers), L<s> for a left mover with code s.   usage: codeword.py "p0,p1,..." [maxlifts]"""
import sys, itertools

def lifts(arr):
    n = len(arr)
    e = [(arr[p] - p) % n for p in range(n)]
    K = sum(1 for p in range(n) if arr[p] < p)
    out = []
    for S in itertools.combinations(range(n), K):
        S = set(S)
        t = [p + e[p] - (n if p in S else 0) for p in range(n)]
        l = 0
        for i in range(n):
            for j in range(i + 1, n):
                D = t[i] - t[j]
                if D > 0:
                    l += (D - 1) // n + 1
                elif D < 0:
                    l += (-D - 1) // n
        out.append((l, sorted(S), t))
    out.sort(key=lambda r: r[0])
    return K, out

def codes(t):
    n = len(t)
    def T(q):
        return t[q % n] + n * (q // n)
    return [sum(1 for q in range(p + 1, p + 3 * n) if T(q) < t[p]) for p in range(n)]

def word(t, K):
    n = len(t); c = codes(t)
    return " ".join(("R%d" % (K - c[p])) if t[p] >= p else ("L%d" % c[p]) for p in range(n))

if __name__ == "__main__":
    arr = [int(v) for v in sys.argv[1].split(",")]
    mx = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    K, L = lifts(arr)
    n = len(arr); X = n * n // 4
    print("n=%d K=%d L=%d E=%d  minimal lifts: %d" % (n, K, L[0][0], X - L[0][0], sum(1 for r in L if r[0] == L[0][0])))
    for l, S, t in L[:mx]:
        if l > L[0][0]:
            break
        print("  ", word(t, K))
