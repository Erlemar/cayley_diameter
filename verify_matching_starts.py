"""Check which antipodal matching inputs permit a first perfect four-turn."""
from functools import cache
from itertools import combinations
from math import comb


@cache
def noncrossing(h):
    if not h:
        return ((),)
    return tuple((2*k+1,)+tuple(1+j for j in inner)+(0,)+tuple(2*k+2+j for j in tail)
                 for k in range(h) for inner in noncrossing(k) for tail in noncrossing(h-k-1))


def all_matchings(sites):
    if not sites:
        yield ()
        return
    for i in range(1, len(sites)):
        for rest in all_matchings(sites[1:i]+sites[i+1:]):
            yield ((sites[0], sites[i]),)+rest


def check_starts(mate, is_noncrossing):
    n = len(mate)
    h = n//2
    w = [v-h if i < v else v+h for i, v in enumerate(mate)]
    possible = False
    for start in range(n):
        vals = [w[j % n]+(j//n)*n for j in range(start, start+4)]
        sites = [(start+j) % n for j in range(4)]
        ends = [(mate[i]-start) % n for i in sites]
        distinct = min(ends) >= 4
        pos = vals[0] > max(vals[1:])
        neg = vals[-1] < min(vals[:-1])
        assert pos == (distinct and ends[0] == max(ends))
        assert neg == (distinct and ends[-1] == min(ends))
        if is_noncrossing:
            assert pos == neg == distinct
        possible |= pos or neg
    return possible


def stuck_count(h):
    return sum(2*h*comb(h-r, 2*r)*(comb(2*r, r)//(r+1))//(h-r) for r in range(h//3+1))


def verify():
    total = 0
    for h in range(3, 7):
        for chords in all_matchings(tuple(range(2*h))):
            mate = [0]*(2*h)
            for a, b in chords:
                mate[a], mate[b] = b, a
            planar = all(not (a < c < b < d or c < a < d < b)
                         for (a, b), (c, d) in combinations(chords, 2))
            check_starts(mate, planar)
            total += 1
    print('Checked all signed starts on', total, 'matchings through six chords.')
    for h in range(3, 11):
        stuck = 0
        for mate in noncrossing(h):
            available = check_starts(mate, True)
            remaining = [i for i, v in enumerate(mate) if (i-v) % (2*h) not in (1, 2*h-1)]
            ears_close = all((i+1) % (2*h) not in remaining for i in remaining)
            assert available != ears_close
            stuck += not available
        assert stuck == stuck_count(h)
        print(h, stuck, 'of', len(noncrossing(h)))


if __name__ == '__main__':
    verify()
