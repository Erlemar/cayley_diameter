"""Right-jumps-only search for a permutation in a fixed binary lift.

Depth-first search over words of T right jumps (token at s jumps over the next three), each lowering the affine
length of the lift by 3 or by 1.  Used to test the schedule "pair gadgets at the start, sweep, last pair at the
end" on the alternating element.           usage: alt_right_only.py n [T]
"""
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")


def main():
    n = int(sys.argv[1])
    b = n // 2
    arr = [((p ^ 1) + b) % n for p in range(n)]
    # minimal lift of the alternating element: even positions (targets p + 1 + b) go left, odd positions go right
    e = [(arr[p] - p) % n for p in range(n)]
    left = set(p for p in range(n) if p % 2 == 0)
    t0 = [p + e[p] - (n if p in left else 0) for p in range(n)]
    L = 0
    for i in range(n):
        for j in range(i + 1, n):
            D = t0[i] - t0[j]
            if D > 0:
                L += (D - 1) // n + 1
            elif D < 0:
                L += (-D - 1) // n
    T = int(sys.argv[2]) if len(sys.argv) > 2 else (L + 2 * (L % 3)) // 3
    il0 = (3 * T - L) // 2
    print("n=%d lift length %d, T=%d, moves of type -1 allowed: %d" % (n, L, T, il0))
    t = list(t0)
    dead = set()
    word = []
    nodes = [0]

    def get(q):
        return t[q % n] + n * (q // n)

    def put(q, v):
        t[q % n] = v - n * (q // n)

    def dfs(ml, il):
        if ml == 0:
            return all(t[i] == i for i in range(n))
        nodes[0] += 1
        if nodes[0] > 3000000:
            return False
        key = (tuple(t), il)
        if key in dead:
            return False
        for s in range(n):
            v0, v1, v2, v3 = get(s), get(s + 1), get(s + 2), get(s + 3)
            sm = (v1 < v0) + (v2 < v0) + (v3 < v0)
            if sm == 3 or (sm == 2 and il > 0):
                put(s, v1); put(s + 1, v2); put(s + 2, v3); put(s + 3, v0)
                word.append("%d%s" % (s, "*" if sm == 2 else ""))
                if dfs(ml - 1, il - (sm == 2)):
                    return True
                word.pop()
                put(s, v0); put(s + 1, v1); put(s + 2, v2); put(s + 3, v3)
        dead.add(key)
        return False

    ok = dfs(T, il0)
    print("right jumps only:", "FOUND " + " ".join(word) if ok else "none (nodes %d)" % nodes[0])


if __name__ == "__main__":
    main()
