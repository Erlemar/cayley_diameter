"""Check two-band routing for cyclic intervals of consecutive labels in either order."""
import argparse
from itertools import permutations, product
from math import comb
from random import Random

from verify_triple_tiles import turn
from verify_weighted_bins import TwelveSiteWords
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_runs import rectangle


def strips(x, descending_only=False):
    n = len(x)
    allowed = {n-1} if descending_only else {1, n-1}
    starts = [i for i in range(n) if (x[i]-x[i-1]) % n not in allowed]
    if not starts:
        starts = [0]
    result = []
    for j, start in enumerate(starts):
        width = (starts[(j+1) % len(starts)]-start) % n or n
        direct = width > 1 and (x[(start+1) % n]-x[start]) % n == 1
        result.append((start, width, direct))
    return result


def linear_pieces(sigma):
    pieces = []
    start = 0
    for j in range(1, len(sigma)+1):
        if j == len(sigma) or abs(sigma[j]-sigma[j-1]) != 1:
            pieces.append((start, j))
            start = j
    return pieces


def reverse_charge(w, d):
    # Each entry is a worst padding price for the preceding blanks and reversed marks.
    small = ((), (0,14,10,0,8,10), (14,12,10,8,6,4),
             (12,12,6,6,6,6), (12,8,4,0,2,4), (8,0,4,2,0,4))
    if w >= 6:
        return 2*((w*d+comb(w,2)) % 3)
    return small[w][d if d < 6 else 3+d%3]


def forward_charge(w, d):
    if d*w == 0:
        return 0
    if d == w == 1:
        return 14
    return 2*((d*w)%3) + 6*(min(w,d) == 1 and (w*d)%3 != 0)


def reverse_word(w, d, at, n, tables):
    word = []
    while w > 11 or (w == 11 and d%3 == 2):
        word.extend(rectangle(d+w-6, 6, at))
        word.extend(tables.word(list(reversed(range(6))), at, n))
        at += 6
        w -= 6
    best = None
    for keep in range(d%3, min(12-w, d)+1, 3):
        local = list(range(w,w+keep)) + list(reversed(range(w)))
        moves = tables.word(local, at+d-keep, n)
        price = 3*len(moves)-w*keep-comb(w,2)
        if best is None or price < best[0]:
            best = price, keep, moves
    _, keep, moves = best
    return word + moves + rectangle(d-keep,w,at)


def verify_small(tables):
    tested = 0
    for w in range(1,12):
        for d in range(24):
            n = max(12, w+d+5)
            for at in {0, (n-w-d)//2, n-w-d}:
                moves = reverse_word(w,d,at,n,tables)
                values = list(range(n))
                values[at:at+w+d] = ([at+j for j in range(w,w+d)]
                                     +[at+j for j in reversed(range(w))])
                for letter in moves:
                    turn(values,letter)
                assert values == list(range(n))
                assert 3*len(moves)-w*d-comb(w,2) <= reverse_charge(w,d)
                tested += 1
    return tested


def chart(x, partitions, play=None):
    n = len(x)
    lift = minimum_lift(x)
    b = max(v-i for i,v in enumerate(lift))
    fixed = {i for i in range(n) if x[i] == (i+b)%n}
    unmoved = [((s in fixed) and (forward or w == 1)) for s,w,forward in partitions]
    if all(unmoved):
        return None
    if any(unmoved):
        seam = next(s for j,(s,_,_) in enumerate(partitions) if unmoved[j-1] and not unmoved[j])
    else:
        seam = min(fixed)
    sigma = [(x[(seam+i)%n]-seam-b)%n for i in range(n)]
    # Preserve supplied strip boundaries even when two small images happen to meet.
    boundaries = {(s-seam)%n for s,_,_ in partitions} | {0,n}
    for start, end in linear_pieces(sigma):
        boundaries.update((start,end))
    cuts = sorted(boundaries)
    pieces = list(zip(cuts,cuts[1:]))
    chosen = {i for i,v in enumerate(sigma) if v > i}
    quota = b-len(chosen)
    for i,v in enumerate(sigma):
        if v == i and quota:
            chosen.add(i)
            quota -= 1
    assert quota == 0 and len(chosen) == b
    front, back = [], []
    for lo,hi in pieces:
        middle = lo
        while middle < hi and middle in chosen:
            middle += 1
        assert all(i not in chosen for i in range(middle,hi))
        if middle > lo:
            order = sorted(range(lo,middle),key=sigma.__getitem__)
            front.append((sigma[order[0]],order))
        if middle < hi:
            back.append((middle,sigma[middle:hi]))
    actual = adjacent = 0
    count = 0
    words = []
    for band in (front,back):
        remaining = list(range(n))
        placed = 0
        word = []
        for _,positions in sorted(band):
            w = len(positions)
            d = remaining.index(min(positions))
            available = remaining[d:d+w]
            rev = w > 1 and available[0] != positions[0]
            assert (available[::-1] if rev else available) == list(positions)
            charge = reverse_charge(w,d) if rev else forward_charge(w,d)
            inversions = w*d+(comb(w,2) if rev else 0)
            if inversions or charge:
                count += 1
            adjacent += inversions
            actual += inversions+charge
            if play:
                if rev:
                    moves = reverse_word(w,d,placed,n,play)
                elif min(d,w) == 1 and max(d,w) <= 2:
                    moves = play.word(list(range(w,w+d))+list(range(w)),placed,n)
                else:
                    moves = rectangle(d,w,placed)
                assert 3*len(moves) <= inversions+charge
                word += moves
            del remaining[d:d+w]
            placed += w
        words.append(word)
    assert sum(outgoing_counts(lift)) == adjacent
    length = 0
    if play:
        combined = words[0]+list(shifted(undo(words[1]),b,n))
        state = [(v+b)%n for v in sigma]
        for letter in combined:
            turn(state,letter,True)
        assert state == list(range(n))
        length = len(combined)
    return b,adjacent,actual,count,length


def check_batches():
    H = (0,14,14,14,14,14,14,16,26,28,28,28,28,30,32,38,
         40,42,42,42,44,46,50,52,54,56,56,58,60,62,64)
    prices = (0,14,14,12,12,8,4)
    maxima = [0]*7
    for widths in product(range(1,7),repeat=6):
        dp = [0]
        for j,w in enumerate(widths):
            best = dp[j]+prices[w]
            size = 0
            for i in range(j,-1,-1):
                if widths[i] == 6:
                    break
                size += widths[i]
                best = min(best,dp[i]+H[size])
            dp.append(best)
            maxima[j+1] = max(maxima[j+1],best)
    assert maxima == [0,14,24,32,42,52,60]


def make_case(widths, signs, rng, offset):
    order = list(range(len(widths)))
    rng.shuffle(order)
    target = [0]*len(widths)
    t = 0
    for k in order:
        target[k] = t
        t += widths[k]
    result = []
    for j,w in enumerate(widths):
        points = range(w) if signs[j] else reversed(range(w))
        result.extend((target[j]+i+offset)%t for i in points)
    return result


def verify(directory):
    tables = TwelveSiteWords(directory) if directory else None
    check_batches()
    rng = Random(71225)
    checked = wide = words = turns = 0
    local = verify_small(tables) if tables else 0
    for n in range(3,8):
        for x in permutations(range(n)):
            for reverse in (False,True):
                pieces = strips(x,reverse)
                row = chart(x,pieces)
                if row and reverse:
                    assert row[3] <= 2*len(pieces)+1
                checked += 1
    for j in range(180):
        k = 1+j%8
        widths = [rng.randint(52,81) for _ in range(k)] if j%3 else [rng.randint(1,16) for _ in range(k)]
        signs = [rng.choice((True,False)) for _ in widths] if j%2 else [False]*k
        x = make_case(widths,signs,rng,rng.randrange(sum(widths)))
        play = tables if j%11 == 7 and len(x)>=12 else None
        for reverse in (False,True):
            pieces = strips(x,reverse)
            row = chart(x,pieces,play)
            if row is None:
                continue
            b,adj,bound,parts,moves = row
            if reverse:
                assert parts <= 2*len(pieces)+1
            if min(w for _,w,_ in pieces) >= 52 and len(pieces)>1:
                assert bound <= b*(len(x)-b)
                wide += 1
            if play:
                words += 1
                turns += moves
            checked += 1
    print(f'Checked {checked} signed-strip charts, including {wide} wide charts.')
    if tables:
        print(f'Replayed {local} local words and {words} complete words with {turns} turns.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables')
    verify(parser.parse_args().tables)
