"""Count 21-site boards taking some partition into three heptads to another."""
from collections import Counter
from functools import lru_cache
from gzip import open as gzip_open
from itertools import combinations, permutations
from math import comb, factorial, prod
from pathlib import Path
from verify_interval_target_extrema import widths_and_scores


def blocks(width, seam):
    return tuple(((i-seam) % (3*width))//width for i in range(3*width))


def refinement(width, seams):
    parts = [blocks(width, a) for a in seams]
    return Counter(zip(*parts))


def signatures(width):
    """All possible output block names for the images of a source partition."""
    return [tuple(rename[v] for v in blocks(width, b))
            for b in range(width) for rename in permutations(range(3))]


def simultaneous_count(width, seams, images, pair_counts):
    # Extend a consistent choice of target block names one seam at a time.
    # A permutation exists exactly when all common-refinement cell sizes agree.
    want = refinement(width, seams)
    partitions = [blocks(width, a) for a in seams]
    wanted_pairs = {(i,j): Counter(zip(partitions[i], partitions[j]))
                    for j in range(len(seams)) for i in range(j)}
    tally = 0
    def visit(chosen):
        nonlocal tally
        j = len(chosen)
        if j == len(seams):
            if Counter(zip(*(images[i] for i in chosen))) == want:
                tally += 1
            return
        for k in range(len(images)):
            if all(pair_counts[x,k] == wanted_pairs[i,j] for i,x in enumerate(chosen)):
                visit((*chosen,k))
    visit(())
    return tally * prod(factorial(v) for v in want.values())


def incidences(width):
    images = signatures(width)
    pairs = {(i,j): Counter(zip(x,y)) for i,x in enumerate(images) for j,y in enumerate(images)}
    totals = [0]*(width+1)
    for k in range(1,width+1):
        for seams in combinations(range(width),k):
            gaps = [(seams[(i+1)%k]-a)%width or width for i,a in enumerate(seams)]
            formula = 6*width*prod(factorial(g) for g in gaps)**3
            independent = simultaneous_count(width,seams,images,pairs)
            assert independent == formula
            totals[k] += formula
    return totals


def exact_multiplicities(totals):
    width = len(totals)-1
    return {j: sum((-1)**(k-j)*comb(k,j)*totals[k] for k in range(j,width+1))
            for j in range(1,width+1)}


def small():
    width = 3
    parts = [blocks(width,a) for a in range(width)]
    patterns = set(signatures(width))
    counts = Counter()
    sign_excess = 0
    for p in permutations(range(3*width)):
        k = sum(tuple(part[x] for x in p) in patterns for part in parts)
        if k:
            counts[k] += 1
            sign_excess += (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
    assert counts == exact_multiplicities(incidences(width))
    assert sign_excess == 18
    return sum(counts.values())


def adjacent(p):
    n = len(p)
    scores = []
    for b in range(n):
        relative = [(v-b)%n for v in p]
        footrule = sum(abs(i-v) for i,v in enumerate(relative))
        inversions = sum(x>y for i,x in enumerate(relative) for y in relative[i+1:])
        scores.append(b*(n-b)-footrule+inversions)
    return max(scores)


def replay(p,word):
    p=list(p)
    for m in word:
        assert 1 <= abs(m) <= len(p)
        sites=[(abs(m)-1+j)%len(p) for j in range(4)]
        old=[p[i] for i in sites]
        for j,i in enumerate(sites):
            p[i]=old[(j+(1 if m>0 else -1))%4]
    assert p == list(range(len(p)))


def check_offset(rows):
    found={}
    for line in rows:
        if not line.startswith('Complete offset 10 budget 37 odd bins '):
            continue
        words=line.split()
        odd=int(words[7])
        assert words[8]=='counts' and odd in (1,3) and odd not in found
        stages=tuple(map(int,words[9:]))
        assert len(stages)==9 and min(stages)>=0 and stages[-1]==0
        assert sum(stages[1:])==2520**3
        found[odd]=stages
    assert set(found)=={1,3}
    return 3*sum(found[1][1:])+sum(found[3][1:])


@lru_cache(None)
def extremal_orders(source, target, shift):
    scored=[]
    for order in permutations(range(7*target,7*target+7)):
        y=[(v-shift)%21 for v in order]
        score=sum(abs(7*source+i-v) for i,v in enumerate(y))
        score-=sum(a>b for i,a in enumerate(y) for b in y[i+1:])
        scored.append((score,order))
    best=min(score for score,_ in scored)
    return [[order for score,order in scored if score==best+extra] for extra in range(4)]


def orbit(x):
    for y in (x,tuple(x.index(i) for i in range(21))):
        for sign in (-1,1):
            for origin in range(21):
                yield tuple((sign*y[(sign*(i-origin))%21]+origin)%21 for i in range(21))


def aligned_even(words_path):
    # Cross-block inversions are fixed by the three target sets. The loss from
    # the best chart score is the sum of the three local losses.
    from itertools import product
    scores={}
    for targets in permutations(range(3)):
        owners=[targets.index(i//7) for i in range(21)]
        for shift,maximum in widths_and_scores((7,7,7),owners):
            if maximum<100:
                continue
            assert maximum<=103
            groups=[extremal_orders(i,b,shift) for i,b in enumerate(targets)]
            for target in (100,102):
                for a in range(maximum-target+1):
                    for b in range(maximum-target-a+1):
                        c=maximum-target-a-b
                        for x,y,z in product(groups[0][a],groups[1][b],groups[2][c]):
                            board=x+y+z
                            scores[board]=max(target,scores.get(board,0))
    assert Counter(scores.values())=={100:47816,102:260}
    remaining=set(scores)
    representatives=set()
    top=set()
    while remaining:
        board=remaining.pop()
        copies=set(orbit(board))
        representative=min(copies)
        representatives.add(representative)
        if scores[board]==102:
            top.add(representative)
        remaining.difference_update(copies)
    assert len(representatives)==4327 and len(top)==32
    witnessed=set()
    with gzip_open(words_path,'rt') as rows:
        for row in rows:
            key,length,*word=row.split()
            board=tuple(bytes.fromhex(key))
            assert board not in witnessed and int(length)==len(word)==34
            assert adjacent(board)==(102 if board in top else 100)
            replay(board,map(int,word))
            witnessed.add(board)
    assert witnessed==representatives
    return len(scores)


if __name__ == '__main__':
    from argparse import ArgumentParser
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--census',type=Path,action='append',
                        help='check an offset-ten census from the seven-block verifier')
    args=parser.parse_args()
    path=Path(__file__).with_name('translated_seven_blocks.txt')
    rows=path.read_text().splitlines()
    assert check_offset(rows)==4*2520**3
    for f in args.census or []:
        assert check_offset(f.read_text().splitlines())==4*2520**3
    for line in rows:
        if line.startswith('Word '):
            _,cap,*word=line.split()
            cap=int(cap)
            p=[(i+10)%21 for i in range(21)]
            if cap==37:
                p[0],p[1]=p[1],p[0]
            assert cap in (37,38) and len(word)==cap
            distance=adjacent(p)
            assert distance==(109 if cap==37 else 110)
            assert distance//3+distance%3==cap
            replay(p,map(int,word))
    assert sorted(int(l.split()[1]) for l in rows if l.startswith('Word '))==[37,38]
    print('Nine-site exhaustive union',small())
    exact=exact_multiplicities(incidences(7))
    total=sum(exact.values())
    assert exact[7]==42
    print('21-site boards by number of source partitions',exact)
    print('Total',total,'even',(total+42)//2,'odd',(total-42)//2)
    print('Odd offset-ten census',4*2520**3,'exact odd and even witnesses',37,38)
    count=aligned_even(path.with_name('aligned_seven_high_words.txt.gz'))
    print('Aligned even boards of adjacent distance 100 or 102, all at four-turn distance 34',count)
