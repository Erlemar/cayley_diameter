"""Check reflected inverses and independently oriented blocks at a common free cut."""
from argparse import ArgumentParser
from itertools import product
from random import Random

from verify_round_one_physical import ROOT, seed_words
from verify_tight_ring_critical_tiles import Chart, base_charts, join
from verify_tight_ring_small_deficits import PURE, board, chart_word, cut_order, physical
from verify_triple_tiles import turn


def reflected_word(word):
    """Start at the reflected landing site of the last right in the old order."""
    h=[1+int(d)//3 for d in word]
    g=[int(d)%3 for d in word]
    return ''.join(str(3*(h[i]-1)+g[i-1]+h[i-1]-h[i]) for i in reversed(range(len(word))))


def mirror_inverse(u):
    inv=[0]*len(u)
    for i,target in enumerate(u):
        inv[target]=i
    return [len(u)-1-i for i in reversed(inv)]


def ordinary(word):
    r,b,p,v=board(word)
    cut=(r[-1]+1)%len(p)
    return cut_order(v,cut)


def reflected_chart(chart):
    # Conjugating an inverse turn by interval reflection preserves its sign.
    def reversed_moves(word):
        return [(1 if g>0 else -1)*(chart.size-2-abs(g)) for g in reversed(word)]
    return Chart(chart.size,chart.lower,reversed_moves(chart.back),reversed_moves(chart.front))


def check_word(word,chart):
    r,b,p,_=board(word)
    assert chart.lower==b and chart.size==len(p)
    u=ordinary(word)
    for g in chart.front:
        assert 1<=abs(g)<=len(p)-3
        turn(u,g)
    u=u[b:]+u[:b]
    for g in chart.back:
        assert 1<=abs(g)<=len(p)-3
        turn(u,g)
    assert u==list(range(len(p)))
    physical(p,chart_word((r[-1]+1)%len(p),chart,len(p)))


def check():
    seeds=seed_words()
    for word in seeds:
        other=reflected_word(word)
        assert word[0] in '012' and word[-1]=='1' and other[0] in '012' and other[-1]=='1'
        assert reflected_word(other)==word and ordinary(other)==mirror_inverse(ordinary(word))
    samples=sorted(seeds)
    rng=Random(1033)
    for _ in range(100):
        factors=[rng.choice(samples) for j in range(3)]
        oriented=[reflected_word(w) if rng.randrange(2) else w for w in factors]
        direct=[]
        for w in oriented:
            size=len(direct)
            direct.extend(size+x for x in ordinary(w))
        assert ordinary(''.join(oriented))==direct
        assert reflected_word(''.join(oriented))==''.join(reflected_word(w) for w in reversed(oriented))
    neutral=base_charts()[3]
    p=PURE*3
    q=reflected_word(p)
    assert q=='13241'*3 and ((PURE*3)[-11:]==ROOT)
    # The archived seam for 12413 corresponds to a cyclic shift of the word.
    # Measured from the last gap of 24131, the ordinary sequence is the same.
    check_word(p,neutral)
    for orientations in product(range(2),repeat=4):
        charts=[reflected_chart(neutral) if t else neutral for t in orientations]
        c=charts[0]
        for d in charts[1:]:
            c=join(c,d)
        w=''.join(q if t else p for t in orientations)
        check_word(w,c)
        assert len(c.front)+len(c.back)==75*len(charts)**2-len(charts)
    # For the chosen cut the first and last old right both skip one.
    # Also check each chart operation on an ordinary permutation of different sign.
    toy=Chart(7,2,[1,-2,3],[-1,4])
    u=list(range(7))
    for g in reversed(toy.back):
        turn(u,-g)
    u=u[-toy.lower:]+u[:-toy.lower]
    for g in reversed(toy.front):
        turn(u,-g)
    v=mirror_inverse(u)
    other=reflected_chart(toy)
    for g in other.front:
        turn(v,g)
    v=v[other.lower:]+v[:other.lower]
    for g in other.back:
        turn(v,g)
    assert v==list(range(7))
    print('Verified all 3666 reflected interval orders, 100 mixed sums, and 16 labeled 120-site charts.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ArgumentParser(description=__doc__).parse_args()
    check()
