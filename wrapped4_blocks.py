"""Assemble sorting words for interval components with different local orders."""

from collections import deque
from itertools import accumulate
import random

from wrapped4_bridge import apply_affine


def exchange(start, a, b, n):
    """Exchange adjacent ordered blocks of lengths a,b when 3 divides one size."""
    if b % 3 == 0:
        for offset in range(0,b,3):
            for head in reversed(range(a)):
                yield (start+offset+head) % n+1
    elif a % 3 == 0:
        for offset in reversed(range(0,a,3)):
            for head in range(b):
                yield -((start+offset+head) % n+1)
    else:
        raise ValueError("An ordered block in this exchange must have multiple-of-three size.")


def compose(blocks):
    """Return the global source and sorting word.

    A block is (sigma, b, word). Its word sorts the local rotation of sigma
    by b with moves entirely inside that block. Empty A or B parts are legal.
    """
    sizes = [len(s) for s,_,_ in blocks]
    starts = [0,*accumulate(sizes)]
    n = starts[-1]
    right = [len(s)-b for s,b,_ in blocks]
    left = [b for _,b,_ in blocks]
    total = sum(left)
    source, word = [], []
    for base,(s,b,local) in zip(starts,blocks):
        if sorted(s) != list(range(len(s))) or not 0 <= b <= len(s):
            raise ValueError("Invalid interval permutation or local offset.")
        if any(not 1 <= abs(g) <= len(s)-3 for g in local):
            raise ValueError("A local move crosses its interval boundary.")
        source.extend((base+v+total) % n for v in s)
        word.extend((base+g if g>0 else g-base) for g in local)

    # At round h the right-moving part of i is immediately before the
    # left-moving part of i+h. Different pairs occupy disjoint intervals.
    positions = [p+b for p,b in zip(starts,left)]
    for h in range(1,len(blocks)):
        for i,a in enumerate(right):
            b = left[(i+h) % len(blocks)]
            word.extend(exchange(positions[i],a,b,n))
            positions[i] += b
    return source, word


def linear_ball(n, radius):
    identity = tuple(range(n))
    words = {identity: ()}
    queue = deque([identity])
    while queue:
        state = queue.popleft()
        word = words[state]
        if len(word) == radius:
            continue
        for j in range(n-3):
            for direction in (1,-1):
                u = state[j:j+4]
                window = u[direction:] + u[:direction]
                child = state[:j] + window + state[j+4:]
                if child not in words:
                    words[child] = (-direction*(j+1),)+word
                    queue.append(child)
    return words


def verify():
    rng = random.Random(198203)
    words = linear_ball(6,3)
    moves = cases = 0
    for _ in range(400):
        blocks = []
        for _ in range(rng.randint(1,10)):
            m = rng.randint(6,13)
            b = 3*rng.randint(0,m//3)
            word = [rng.choice((-1,1))*rng.randint(1,m-3) for _ in range(rng.randint(0,7))]
            local = apply_affine(range(m),[-v for v in reversed(word)])
            blocks.append(([(v-b) % m for v in local],b,word))
        source, path = compose(blocks)
        n = len(source)
        end = apply_affine(source,path)
        cross = sum((len(s)-b)*bb for i,(s,b,_) in enumerate(blocks)
                    for j,(_,bb,_) in enumerate(blocks) if i != j)
        assert len(path) == sum(len(w) for _,_,w in blocks)+cross//3
        assert [v % n for v in end] == list(range(n))
        cases += 1
        moves += len(path)
    print(f"{len(words)} independent choices per six-site interval; "
          f"{cases} assembled words and {moves:,} moves replayed.")


if __name__ == "__main__":
    verify()
