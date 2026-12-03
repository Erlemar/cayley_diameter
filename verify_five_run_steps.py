"""Exact diameter when the five increasing runs occur in circular steps of two."""

from pathlib import Path
from random import Random

from verify_four_run_diameter import rectangle_cost
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_growth import all_cut_bounds, envelope, inflate_word, inflated_permutation
from wrapped4_runs import rectangle
from wrapped4_single_site import turn


def board(x,y,z,t,c,d):
    m = x+y+z+t
    n = m+c+d
    b = x+z+c
    relative = (*range(y+t,y+t+x), *range(y), *range(y+t+x,m), *range(y,y+t), *range(m,n))
    return [(v+b)%n for v in relative]


def routes(x,y,z,t,c,d):
    return (
        ((x,y,z), (x+z,y+t,c), (y+t,x+z+c,d)),
        ((x,y,z), (x+z,y+t+d,c), (y+t,x+z,d)),
    )


def budget(n):
    return (n*n//4+4)//3 - (n%6 == 3)


def residuals():
    checked = [0,0]
    needed = set()
    for x in range(1,41):
        for y in range(1,41//x+1):
            for t in range(1,41//x+1):
                for z in range(1,1+(40-x*y-x*t)//t):
                    q = x*y+x*t+z*t
                    m = x+y+z+t
                    for imbalance in range(-12,13):
                        loss = q + imbalance**2//4
                        if loss > 40:
                            continue
                        difference = imbalance-x-z+y+t
                        # Larger minima can occur only at a retained size at most 20.
                        for low in range(11 if m+abs(difference) <= 20 else 5):
                            c = low+max(difference,0)
                            d = low+max(-difference,0)
                            n = m+c+d
                            if n < 12 or c+d == 0 or (low > 4 and n > 20):
                                continue
                            strict = n%6 == 3
                            if (strict and loss <= 5) or (not strict and m <= 12):
                                continue
                            goal = budget(n)
                            if n*n//4-loss+42 <= 3*goal:
                                continue
                            case = (x,y,z,t,c,d)
                            costs = [sum(rectangle_cost(u,v) for _,u,v in route) for route in routes(*case)]
                            checked[strict] += 1
                            if min(costs) > goal:
                                needed.add(case)
    assert checked == [136484,39840]
    assert len(needed) == 229
    return needed


def replay(p,word):
    n = len(p)
    test = list(p)
    for v in word:
        assert 1 <= abs(v) <= n
        turn(test,abs(v)-1,4,1 if v > 0 else -1)
    assert test == list(range(n))


def check_routes():
    rng = Random(521649)
    total = 0
    for _ in range(240):
        x,y,z,t = (rng.randint(1,14) for _ in range(4))
        c,d = rng.randrange(12),rng.randrange(12)
        if c+d == 0:
            d = 1
        p = board(x,y,z,t,c,d)
        n = len(p)
        if n < 12:
            continue
        b = x+z+c
        score = b*(n-b)-(x*y+x*t+z*t)
        assert sum(outgoing_counts(minimum_lift(p))) == score
        for route in routes(x,y,z,t,c,d):
            assert sum(u*v for _,u,v in route) == score
            first,second,last = [rectangle(u,v,s) if u*v else [] for s,u,v in route]
            word = first+second+list(shifted(undo(last),b,n))
            assert len(word) == sum(rectangle_cost(u,v) for _,u,v in route)
            replay(p,word)
            total += len(word)
    return total


def check_growth(case,p,word):
    x,y,z,t,c,d = case
    b = x+z+c
    n = len(p)
    bounds = all_cut_bounds(envelope(n,word))
    exterior = [*range(x+y+z+t,n),0]
    right = next(j for j in exterior if bounds[j][1] <= j+b)
    left = next(j for j in exterior if bounds[j][0] >= j+b-n)
    packets = [(right,1),(left,-1)]
    enlarged = inflated_permutation(p,b,packets)
    size = len(enlarged)
    expected = board(x,y,z,t,c+3,d+3)
    assert any(all((expected[(i+r)%size]-r)%size == enlarged[i] for i in range(size)) for r in range(size))
    moves = inflate_word(n,b,word,packets)
    assert len(moves)-len(word) == budget(size)-budget(n)
    replay(enlarged,moves)
    return len(moves)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    needed = residuals()
    found = set()
    turns = grown = extra = 0
    for line in Path(__file__).with_name('five_run_step_words.txt').read_text().splitlines():
        values = list(map(int,line.split()))
        case = tuple(values[:6])
        word = values[7:]
        assert case in needed-found and len(word) == values[6]
        p = board(*case)
        assert len(word) <= budget(len(p))
        replay(p,word)
        found.add(case)
        turns += len(word)
        if min(case[-2:]) >= 2:
            extra += check_growth(case,p,word)
            grown += 1
    assert found == needed and grown == 118
    print('Seeds',len(found),'turns',turns,'grown boards',grown,'grown turns',extra,flush=True)
    print('Turns replayed in independently generated rectangle words',check_routes(),flush=True)
