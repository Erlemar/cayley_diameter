"""Check the weighted crossing identity with split fixed intervals and replay its two gatherings."""

import argparse
from itertools import accumulate, permutations
import mmap
from pathlib import Path
from random import Random

from verify_split_bin_words import Intervals
from verify_triple_tiles import turn
from verify_weighted_bins import allowance, arc_data, potential, saving
from wrapped4_general import shifted, undo
from wrapped4_runs import rectangle


def rectangle_charge(a, b):
    if a*b == 0:
        return 0
    if a == b == 1:
        return 14
    return 2*(a*b%3) + 6*(min(a, b) == 1 and a*b%3 != 0)


def routes(perm, widths, offsets):
    starts = list(accumulate(widths, initial=0))
    positive, reverse, singles, crossings = arc_data(perm, widths)
    front, back = [], []
    for i, dest in enumerate(perm):
        w, e = widths[i], offsets[i]
        assert w == widths[dest]
        if i == dest:
            assert 0 <= e <= w
            if e:
                front.append((starts[i], starts[i]+w-e, e, i, True))
            if w-e:
                back.append((starts[i]+e, starts[i], w-e, i, True))
        else:
            assert not e and w >= 6
            (front if i in positive else back).append((starts[i], starts[dest], w, i, False))
    front.sort(key=lambda q: q[1])
    back.sort(key=lambda q: q[0])
    n = starts[-1]
    b = sum(item[2] for item in front)
    adjacent = premiums = 0
    fixed_depth = {}
    passes = []
    for side, blocks in enumerate((front, back)):
        remaining = list(range(n))
        requests = []
        for source, dest, w, i, fixed in blocks:
            start = (source, dest)[side]
            depth = remaining.index(start)
            assert remaining[depth:depth+w] == list(range(start, start+w))
            del remaining[depth:depth+w]
            adjacent += w*depth
            if fixed:
                fixed_depth[i, side] = depth
                premiums += rectangle_charge(w, depth)
            else:
                premiums += allowance(w, depth)
            requests.append((source, dest, w, depth, fixed))
        passes.append(requests)
    movers = [i for i, j in enumerate(perm) if i != j]
    singles_cost = sum(widths[i]**2 for i in singles)
    weighted_crossings = sum(widths[i]*widths[j] for i, j in crossings)
    local_area = sum(e*(w-e) for e, w in zip(offsets, widths))
    q2 = sum(widths[i]**2 for i in movers) + singles_cost + 2*weighted_crossings
    assert 2*(b*(n-b)-local_area-adjacent) == q2
    fixed_penalty = a = c = 0
    for i, dest in enumerate(perm):
        w, e = widths[i], offsets[i]
        if i == dest:
            assert fixed_depth.get((i, 0), c) == c and fixed_depth.get((i, 1), a) == a
            fixed_penalty += 2*(rectangle_charge(e, c)+rectangle_charge(w-e, a))
            fixed_penalty += potential(a)+potential(c)-potential(a+e)-potential(c+w-e)
            a += e
            c += w-e
        else:
            a += w*(i in positive)
            c += w*(i in reverse)
    assert a == b and c == n-b
    right = (fixed_penalty + potential(b) + potential(n-b) - sum(saving(widths[i]) for i in movers)
             - singles_cost - 2*weighted_crossings + 2*(len(singles)+len(crossings)))
    assert 2*(adjacent+premiums+local_area-b*(n-b)) <= right
    return b, passes, adjacent+premiums


def replay(perm, widths, offsets, rng, tables):
    b, passes, middle_cap = routes(perm, widths, offsets)
    starts = list(accumulate(widths, initial=0))
    n = starts[-1]
    source, skeleton, first, last = [], [], [], []
    for i, dest in enumerate(perm):
        w, e = widths[i], offsets[i]
        local = list(range(w))
        rng.shuffle(local)
        source.extend(starts[dest]+j for j in local)
        if i == dest:
            a, c = tables.local_word(local, e)
            first.extend(shifted(a, starts[i], n))
            last.extend(shifted(c, starts[i], n))
            skeleton.extend(starts[i]+(j-e)%w for j in range(w))
        else:
            skeleton.extend(starts[dest]+j for j in local)
    words = []
    for side, requests in enumerate(passes):
        state = list(range(n)) if side else skeleton[:]
        word = []
        placed = 0
        for src, dest, w, depth, fixed in requests:
            want = skeleton[src:src+w] if side else list(range(dest, dest+w))
            marks = state[placed+depth:placed+depth+w]
            if fixed:
                assert marks == want
                if depth and min(w, depth) == 1 and max(w, depth) <= 2:
                    small = list(range(w, w+depth)) + list(range(w))
                    steps = tables.index.word(small, placed, n)
                else:
                    steps = rectangle(depth, w, placed) if depth else []
            else:
                r = 0 if w%3 == 0 else depth%3
                relative = list(range(w, w+r)) + [want.index(v) for v in marks]
                steps = tables.index.word(relative, placed+depth-r, n)
                if depth > r:
                    steps += rectangle(depth-r, w, placed)
            for move in steps:
                turn(state, move)
            assert state[placed:placed+w] == want
            placed += w
            word.extend(steps)
        words.append(word)
    assert 3*sum(map(len, words)) <= middle_cap
    path = first + words[0] + list(shifted(undo(words[1])+last, b, n))
    state = [(v+b)%n for v in source]
    for move in path:
        turn(state, move, True)
    assert state == list(range(n))
    return len(path)


def check_uniform_quotas():
    checks = 0
    for f in range(1, 15):
        for h in range(16):
            for w in (7, 13, 19, 32, 58):
                for total in range(f*w+1):
                    low, high_count = divmod(total, f)
                    t = abs(f*w-2*total)
                    # The smallest admissible global imbalance gives the hardest inequality.
                    d = max(0, t-w*h)
                    local = (f-high_count)*(w-2*low)**2 + high_count*(w-2*low-2)**2
                    assert f*local <= t*t + f*f
                    assert 2*t*t <= f*(d*d+2*w*w*h+(w*w if f == h+1 else 0))
                    checks += 1
    for r in range(2, 8):
        for coarse in permutations(range(r)):
            for c in (0, 1, 8, 16):
                selected = False
                for b in range(r):
                    pi = [(x-b)%r for x in coarse]
                    p = sum(j > i for i, j in enumerate(pi))
                    f = sum(j == i for i, j in enumerate(pi))
                    selected |= 0 <= 17*(b-p)+c <= 17*f
                assert selected
    print(f"Verified {checks} quota and imbalance inequalities.")


def verify(directory):
    tables = Intervals(directory) if directory else None
    if tables:
        for e in (1, 2, 4, 5):
            with (Path(directory)/f'w4_packet_radius_{e}.bin').open('rb') as source:
                tables.tables[e] = mmap.mmap(source.fileno(), 0, access=mmap.ACCESS_READ)
    rng = Random(627119)
    count = words = turns = 0
    for k in range(2, 9):
        for perm in permutations(range(k)):
            play = tables and count%557 == 0 and k >= 3
            widths = [0]*k
            offsets = [0]*k
            for i, dest in enumerate(perm):
                if i == dest:
                    widths[i] = 12 if play else rng.randint(1, 36)
                    offsets[i] = rng.randint(0, widths[i])
                elif not widths[i]:
                    width = rng.randint(6, 10 if play else 35)
                    j = i
                    while not widths[j]:
                        widths[j] = width
                        j = perm[j]
            routes(perm, widths, offsets)
            if play:
                turns += replay(perm, widths, offsets, rng, tables)
                words += 1
            count += 1
    print(f"Verified {count} coarse permutations and replayed {words} words with {turns} turns.")
    check_uniform_quotas()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--tables", help="Directory with the twelve-site distance tables")
    verify(parser.parse_args().tables)
