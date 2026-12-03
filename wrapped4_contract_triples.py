"""Lift correcting circular jumps through a removable ordered triple of labels.

A step is (zero-based start, width minus one, orientation). Orientations +1
and -1 rotate a window left and right. Zero reverses a decreasing window.
The physical sorting word uses signed one-based starts on the original circle.
"""

from functools import lru_cache
from itertools import permutations
from random import Random

from wrapped4_general import SHORT_LEFT, minimum_lift, outgoing_counts, shifted, undo


def value(lift, i):
    n = len(lift)
    return lift[i % n] + (i // n)*n


def is_correcting(lift, start, h, sign):
    run = [value(lift, start+j) for j in range(h+1)]
    if sign == 0:
        return all(a > b for a, b in zip(run, run[1:]))
    return (run[0] > max(run[1:]) if sign > 0 else run[-1] < min(run[:-1]))


def jump(lift, start, h, sign):
    assert 0 < h < len(lift) and is_correcting(lift, start, h, sign)
    n = len(lift)
    run = [value(lift, start+j) for j in range(h+1)]
    for j in range(h+1):
        i = start+j
        label = run[h-j] if sign == 0 else run[(j+sign) % (h+1)]
        lift[i % n] = label - (i//n)*n


def centered(lift):
    n = len(lift)
    if n == 0:
        return ()
    displacement = sum(lift) - n*(n-1)//2
    assert displacement % n == 0
    return tuple(v - displacement//n for v in lift)


def compress(lift, start):
    """Place the deleted source triple last and close the gaps in both orders."""
    n = len(lift)
    m = n-3
    seam = (start+3) % n
    fine = [value(lift, seam+i)-seam for i in range(n)]
    t = fine[m]
    assert fine[m:] == [t,t+1,t+2]
    child = []
    for v in fine[:m]:
        period, rank = divmod(v-t-3, n)
        assert rank < m
        child.append(period*m+rank)
    return seam, fine, centered(child)


def expand_jumps(fine, path):
    n = len(fine)
    m = n-3
    packet = {v % n for v in fine[m:]}
    slots = list(range(m))
    result = []

    def act(i, h, sign):
        jump(fine, i, h, sign)
        result.append((i % n, h, sign))

    def in_packet(i):
        return fine[i % n] % n in packet

    for start, h, sign in path:
        first = slots[start]
        end = first + (slots[(start+h) % m]-first) % n
        if end-first == h:
            act(first, h, sign)
            continue
        assert end-first == h+3
        t = next(i for i in range(first,end) if in_packet(i))
        across = (sign > 0 and value(fine,t) < value(fine,first)
                  or sign < 0 and value(fine,t) > value(fine,end))
        if sign == 0:
            # All regular targets decrease. If one on the left is too small
            # for a leftward evacuation, every one on the right is smaller.
            if all(value(fine,i) > value(fine,t+2) for i in range(first,t)):
                while t > first:
                    act(t-1,3,1)
                    t -= 1
                act(first+3,h,0)
            else:
                while t+2 < end:
                    act(t,3,-1)
                    t += 1
                act(first,h,0)
        elif across:
            # The longer rectangle has h+3 passive labels, all inverted with the pivot.
            if sign > 0:
                act(first,3,sign)
                act(first+3,h,sign)
            else:
                act(end-3,3,sign)
                act(first,h,sign)
        elif sign > 0:
            while t+2 < end:
                act(t,3,-1)
                t += 1
            act(first,h,sign)
        else:
            while t > first:
                act(t-1,3,1)
                t -= 1
            act(first+3,h,sign)
        retained = [i % n for i in range(first,end+1) if not in_packet(i)]
        assert len(retained) == h+1
        for j,i in enumerate(retained):
            slots[(start+j)%m] = i

    while True:
        descent = next((i for i in range(n) if value(fine,i) > value(fine,i+1)), None)
        if descent is None:
            return result
        if in_packet(descent):
            act(descent-2,3,-1)
        else:
            assert in_packet(descent+1)
            act(descent,3,1)


def candidates(lift):
    for h in range(min(3,len(lift)-1),0,-1):
        for start in range(len(lift)):
            for sign in (1,-1) if h > 1 else (1,):
                if is_correcting(lift,start,h,sign):
                    yield start,h,sign


@lru_cache(maxsize=120000)
def small_route(lift):
    """Optimize the cost of short correcting jumps on the residual affine order."""
    best = None
    for turn in candidates(lift):
        y = list(lift)
        jump(y,*turn)
        cost, rest = small_route(tuple(y))
        cost += (0,14,10,0)[turn[1]]
        if best is None or cost < best[0]:
            best = cost, (turn,)+rest
            if cost == 0:
                break
    return best if best is not None else (0,())


def correcting_route(lift, allow_reversal=False):
    n = len(lift)
    if n >= 4:
        start = next((j for j in range(n)
                      if value(lift,j+2) == value(lift,j)+2 and
                         value(lift,j+1) == value(lift,j)+1), None)
        if start is not None:
            seam, fine, child = compress(lift,start)
            path, core = correcting_route(child, allow_reversal)
            return [((i+seam)%n,h,sg) for i,h,sg in expand_jumps(fine,path)], core
    if n == 3 and allow_reversal:
        for i in range(n):
            if is_correcting(lift,i,2,0):
                remaining = list(lift)
                jump(remaining,i,2,0)
                if remaining == list(range(n)):
                    return [(i,2,0)], n
    if n <= 6:
        return list(small_route(tuple(lift))[1]), n
    y = list(lift)
    path = []
    while True:
        turn = next(candidates(y),None)
        if turn is None:
            return path,n
        jump(y,*turn)
        path.append(turn)


def sorting_word(x, allow_reversal=False):
    if len(x) < 6 or sorted(x) != list(range(len(x))):
        raise ValueError("Expected a permutation on at least six sites")
    lift = minimum_lift(x)
    path, core = correcting_route(lift, allow_reversal)
    word = []
    for i,h,sg in path:
        if sg == 0:
            assert h == 2
            word.extend(shifted((1,2,3,-1,-3),i,len(x)))
        elif h == 3:
            word.append(sg*(i+1))
        else:
            correction = SHORT_LEFT[h] if sg < 0 else undo(SHORT_LEFT[h])
            word.extend(shifted(correction,i,len(x)))
    return word, core


TRANSPOSITIONS = {
    1: (3,3,-2,-3,-1), 2: (3,1,-3,-2,-1), 3: (2,2,-1,-2,-1),
    4: (-1,-2,-1,-2,-1), 5: (-3,1,2,3,-1),
}
THREE_CYCLES = {
    (1,1): (2,2,-1,-2), (1,2): (-2,1,1,-2), (1,3): (1,-2),
    (2,1): (-2,-1,2,2), (2,2): (1,1,2,2), (2,3): (2,1,-2,-3),
    (3,1): (-1,2), (3,2): (-1,-2,3,2), (3,3): (1,4,-3,-1),
}


def sparse_cycle_word(n, sites, reverse=False):
    """Rotate the entries of two or three specified sites, fixing every other label.

    The sites are increasing on a chosen unwrapped interval of a physical
    circle. Starting from identity, the new entry at each site is the next
    site's old entry. Reverse selects the opposite cycle.
    """
    if (n < 7 or len(sites) not in (2,3) or any(x >= y for x,y in zip(sites,sites[1:]))
            or sites[-1]-sites[0] >= n):
        raise ValueError("Use two or three increasing sites within one period of size at least seven")
    start, end = sites[0], sites[-1]
    prefix = []
    if len(sites) == 2:
        while end-start > 5:
            prefix.append(start % n + 1)
            start += 3
        core = TRANSPOSITIONS[end-start]
    else:
        middle = sites[1]
        while middle-start > 3:
            prefix.append(start % n + 1)
            start += 3
        while end-middle > 3:
            end -= 3
            prefix.append(-(end % n + 1))
        core = THREE_CYCLES[middle-start,end-middle]
    answer = prefix + list(shifted(core,start,n)) + undo(prefix)
    return undo(answer) if reverse else answer


def compile_word(lift, starts, word):
    """Lift a signed four-turn word through several disjoint ordered triples.

    The old rank zero is the first unmarked source in 0..n-1. The return
    values are the physical word, its threefold excess over the original
    affine length, and its upper bound in (79). The input lift is preserved.
    """
    from wrapped4_bridge import apply_affine

    fine = list(lift)
    n = len(fine)
    starts = tuple(starts)
    covered = {(s+j) % n for s in starts for j in range(3)}
    if len(covered) != 3*len(starts) or any(
            value(fine,s+j) != value(fine,s)+j for s in starts for j in (1,2)):
        raise ValueError("The marked triples must be disjoint and increasing at consecutive targets")
    slots = [i for i in range(n) if i not in covered]
    m = len(slots)
    target_starts = tuple(value(fine,s) % n for s in starts)
    packets = {fine[i] % n for i in covered}
    targets = sorted(set(range(n))-packets)
    rank = {v:j for j,v in enumerate(targets)}
    raw = [(fine[i]//n)*m + rank[fine[i] % n] for i in slots]
    child = centered(raw)
    if word and m < 4:
        raise ValueError("A nonempty rank word requires four distinct singleton sites")
    result = []
    extra = 0
    old_count = 0

    def turn(i, sign):
        letter = sign*(i % n + 1)
        fine[:] = apply_affine(fine, (letter,))
        result.append(letter)

    for letter in word:
        old_count += 1
        s = abs(letter)-1
        if not 0 <= s < m:
            raise ValueError("Invalid signed start on the contracted circle")
        direction = 1 if letter > 0 else -1
        first = slots[s]
        last = first + (slots[(s+3) % m]-first) % n
        anchor = first if direction > 0 else last
        width = last-first+1

        def entry(t):
            return direction*value(fine,anchor+direction*t)

        def oriented_turn(t, sign):
            turn(anchor+direction*t-(3 if direction < 0 else 0), direction*sign)

        pivot = entry(0)
        high = []
        t = 1
        while t < width:
            b = entry(t)
            if (direction*b) % n in packets:
                if b > pivot:
                    high.append(t)
                t += 3
                continue
            if b > pivot:
                lo, hi = sorted((direction*b,direction*pivot))
                extra += sum((hi-1-r)//n - (lo-r)//n for r in target_starts)
            t += 1
        limit = width
        for t in reversed(high):
            while t+3 < limit:
                oriented_turn(t,-1)
                t += 1
            limit -= 3
        assert (limit-1) % 3 == 0
        for t in range(0,limit-1,3):
            oriented_turn(t,1)
        singles = [i % n for i in range(first,last+1) if fine[i % n] % n not in packets]
        assert len(singles) == 4
        for j,i in enumerate(singles):
            slots[(s+j) % m] = i

    # A successful rank word left the periodic singleton sequence increasing.
    regular = [i for i in range(n) if fine[i] % n not in packets]
    if any(value(fine,i) >= value(fine,j) for i,j in
           zip(regular,regular[1:] + [regular[0]+n] if regular else [])):
        raise ValueError("The proposed word does not sort the contracted affine order")
    while True:
        i = next((j for j in range(n) if value(fine,j) > value(fine,j+1)), None)
        if i is None:
            break
        if fine[i] % n in packets:
            steps = 3 if fine[(i+1) % n] % n in packets else 1
            for j in range(steps):
                turn(i-2+j,-1)
        else:
            assert fine[(i+1) % n] % n in packets
            turn(i,1)
    assert fine == list(range(n))
    excess = 3*len(result)-sum(outgoing_counts(lift))
    bound = 3*old_count-sum(outgoing_counts(child))+6*extra
    assert excess <= bound
    return result, excess, bound


def verify():
    rng = Random(80350)
    paths = contractions = turns = perfect = 0

    def check(x):
        nonlocal paths, contractions, turns, perfect
        n = len(x)
        lift = minimum_lift(x)
        area = sum(outgoing_counts(lift))
        path, core = correcting_route(lift)
        for g in path:
            jump(lift,*g)
        assert lift == list(range(n)) and area == sum(h for _,h,_ in path)
        word, same_core = sorting_word(x)
        assert core == same_core
        assert 3*len(word) == area + sum((0,14,10,0)[h] for _,h,_ in path)
        y = list(x)
        for g in word:
            ix = [(abs(g)-1+j)%n for j in range(4)]
            vals = [y[i] for i in ix]
            for j,i in enumerate(ix):
                y[i] = vals[(j+(1 if g>0 else -1))%4]
        assert y == list(range(n))
        paths += 1
        contractions += (n-core)//3
        turns += len(word)
        perfect += 3*len(word) == area

    for n in (6,7):
        for x in permutations(range(n)):
            check(x)
    for _ in range(500):
        n = rng.randrange(2,9)
        p = list(range(n))
        rng.shuffle(p)
        for _ in range(rng.randrange(2,12)):
            s, t = rng.randrange(len(p)+1), rng.randrange(len(p)+1)
            p = [u+3*(u>=t) for u in p]
            p[s:s] = range(t,t+3)
            shift = rng.randrange(len(p))
            p = p[shift:]+p[:shift]
        check(p)
    print(f"{paths} physical paths, {contractions} affine contractions, {turns} turns, "
          f"{perfect} attained the adjacent length divided by three")


if __name__ == "__main__":
    verify()
