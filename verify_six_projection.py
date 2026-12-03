"""Check a sharp obstruction to placing a prescribed ordered six on the sixteen-cycle."""
from itertools import chain


N = 16
SOURCE = bytes((7, 6, 5, 4, 3, 2))
TARGET = bytes(range(10, 16))


def moves():
    for start in range(N):
        for sign in (1, -1):
            table = bytearray(range(256))
            for j in range(4):
                table[(start+j) % N] = (start+(j-sign) % 4) % N
            yield sign*(start+1), bytes(table)


MOVES = dict(moves())


def ball(root, radius):
    parents = {root: 0}
    front = [root]
    for _ in range(radius):
        following = []
        for p in front:
            for move, table in MOVES.items():
                q = p.translate(table)
                if q not in parents:
                    parents[q] = move
                    following.append(q)
        front = following
    return parents, front


def to_root(p, parents):
    while parents[p]:
        move = -parents[p]
        yield move
        p = p.translate(MOVES[move])


def verify():
    left, frontier = ball(SOURCE, 6)
    right, _ = ball(TARGET, 7)
    if not left.keys().isdisjoint(right):
        raise ValueError("A word of length at most thirteen exists")
    for p in frontier:
        for letter, table in MOVES.items():
            q = p.translate(table)
            if q not in right:
                continue
            start = [-m for m in reversed(list(to_root(p, left)))]
            word = list(chain(start, [letter], to_root(q, right)))
            at = SOURCE
            for m in word:
                at = at.translate(MOVES[m])
            if len(word) != 14 or at != TARGET:
                raise ValueError("Invalid upper witness")
            print(f"Disjoint six- and seven-move balls: {len(left):,} and {len(right):,} placements.")
            print("Fourteen-move word", *word)
            return
    raise ValueError("No fourteen-move witness")


if __name__ == "__main__":
    verify()
