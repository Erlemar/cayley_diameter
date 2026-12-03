"""Shortest words for every rotation on at least nine labeled sites.

The designated token has the minimum possible number of nonpivot appearances
among shortest words. The argument and the finite seeds are in the research note.
"""
from wrapped4_single_site import pivot, project, turn
import sys


def parity_bound(t):
    return t // 3 + t % 3


def rotation_distance(n, b):
    b %= n
    extra = 2 if min(b, n-b) == 1 and (n-1) % 3 else 0
    return parity_bound(b*(n-b)) + extra


def min_three(n, b):
    u, v = sorted((b % n, n-b % n))
    return int(u*v % 3 != 0 and not (u == 2 and v % 3 == 2))


BASE = {
    (2, 4): (3, 3, 1, 1),
    (2, 5): (-3, -4, 1, 1),
    (4, 4): (-2, 5, 3, 3, 1, -4),
    (4, 5): (-3, -4, 5, 6, 5, 2, 1, -4),
    (5, 4): (-2, -3, 1, 5, 5, 3, -6, 3),
    (5, 5): (-3, -4, 1, 1, -5, -6, -7, 4, 3),
}


def shifted(mv, delta, n):
    return (1 if mv > 0 else -1) * (1 + (abs(mv) - 1 + delta) % n)


def raw(u, v):
    n = u + v
    word = []
    if u == 0:
        return word, 0
    if u % 3 == 0:
        for offset in range(0, u, 3):
            word.extend(range(offset + v, offset, -1))
        return word, 0
    if v % 3 == 0 or (v < u and v <= 2):
        w, mark = raw(v, u)
        return [(1 if mv < 0 else -1) * (1 + (-abs(mv)-2) % n) for mv in w], -mark % n
    if u == 2 and v % 3 == 2:
        end = -2 * (n-1)
        return [pivot(n-1, t, -1) for t in range(0, end, -3)], 0
    if u == 1:
        base = 4 if v % 3 == 1 else 5
        for size in range(v, base, -3):
            word.append(-(size-2))
        word.extend((2, 1, 2, 1) if base == 4 else (1, 1, -3, 2, 1))
        return word, v-1
    # Move lower triples to the left, then upper triples to the right.
    a = 2 if u == 2 else 3 + u % 3
    c = 3 + v % 3
    for left in range(0, u-a, 3):
        word.extend(range(left + v, left, -1))
    offset = u-a
    for width in range(v, c, -3):
        word.extend(-(offset + width-2 + j) for j in range(a))
    word.extend(shifted(mv, offset, n) for mv in BASE[a, c])
    return word, 0


def rotation_word(n, b, marked=0):
    if n < 9:
        raise ValueError("The rotation theorem assumes at least nine sites.")
    b %= n
    w, start = raw(b, n-b)
    return [shifted(v, marked-start, n) for v in w]


def verify():
    count = 0
    for n in range(9, 66):
        for b in range(n):
            marked = (7*b+3) % n
            word = rotation_word(n, b, marked)
            p = [(i+b) % n for i in range(n)]
            t, short = 0, 0
            for v in word:
                t, size, _ = project(n-1, t, shifted(v, -marked, n))
                short += size == 3
                turn(p, abs(v)-1, 4, 1 if v > 0 else -1)
            assert p == list(range(n)) and len(word) == rotation_distance(n, b), (n, b)
            assert short == min_three(n, b), (n, b, short)
            count += 1
    print(f"Replayed {count} shortest rotation words and counted every designated-token move.")


def check_balls():
    """Independently exclude a shorter word by testing two physical balls."""
    count = 0
    for n in range(9, 13):
        depths = [(rotation_distance(n, b)-2) for b in range(1, n)]
        root = bytes(range(n))
        balls = [{root}]
        front = {root}
        moves = []
        for i in range(n):
            for sign in (1, -1):
                q = list(root)
                turn(q, i, 4, sign)
                moves.append(bytes.maketrans(root, bytes(q)))
        for _ in range((max(depths)+1)//2):
            front = {p.translate(g) for p in front for g in moves} - balls[-1]
            balls.append(balls[-1] | front)
        for b, length in enumerate(depths, 1):
            shift = bytes.maketrans(root, root[b:]+root[:b])
            a, c = length//2, (length+1)//2
            assert not any(p.translate(shift) in balls[c] for p in balls[a]), (n, b)
            count += 1
    print(f"Excluded all shorter words for {count} nonidentity rotations on 9 through 12 sites.")


if __name__ == "__main__":
    check_balls() if sys.argv[1:] == ["balls"] else verify()
