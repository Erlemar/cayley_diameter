"""Sharp bounds for pairwise crossing chords with few fixed sites."""
from functools import cache
from itertools import product
from pathlib import Path

from wrapped4_chord_families import plan
from wrapped4_growth import inflate_word, inflated_permutation, supported_gaps
from wrapped4_runs import plan as run_plan
from wrapped4_single_site import turn


def circle(gaps):
    bits = "".join("0"+"1"*g for g in gaps)
    sites = [i for i,x in enumerate(bits) if x == "1"]
    k = len(sites)//2
    assert len(sites) == 2*k
    p = list(range(len(bits)))
    for i,j in zip(sites, sites[k:]):
        p[i],p[j] = j,i
    return p


def rectangle_cost(a,b):
    a,b = sorted((a,b))
    if a == 0:
        return 0
    cost = a*b//3 + a*b%3
    if a == 1 and b%3:
        return 5 if b == 1 else cost+2
    return cost


def cap(n):
    return (n*n//4+4)//3


def replay(p,word):
    p = p.copy()
    assert len(word) <= cap(len(p))
    for m in word:
        assert 1 <= abs(m) <= len(p)
        turn(p,abs(m)-1,4,1 if m>0 else -1)
    assert p == list(range(len(p)))


@cache
def directional(residues, first):
    return plan("0".join("1"*r for r in residues), first)[0]


def gather(k,ranks,first):
    bounds = (0,*ranks,k)
    gaps = tuple((b-a)%3 for a,b in zip(bounds,bounds[1:]))
    area = sum(ranks) if first == "0" else len(ranks)*k-sum(ranks)
    return (area+directional(gaps,first))//3


def fixed_seam(k,g):
    for i in range(3):
        first = g[i]
        points = [first,first+g[(i+1)%3]]
        a = [v for v in points if v < k]
        b = [v-k for v in points if v > k]
        ties = points.count(k)
        for t in range(ties+1):
            left = gather(k,a+[k]*t,"0")
            right = gather(k,[0]*(ties-t)+b,"1")
            if 2*(left+right)+rectangle_cost(k,k) <= cap(2*k+3):
                return True
    return False


def run_seams(p):
    n = len(p)
    for v in (p, [-p[-i%n]%n for i in range(n)]):
        for s in range(n):
            if s and (v[s]-v[s-1])%n == 1:
                continue
            x = [(v[(i+s)%n]-s)%n for i in range(n)]
            _,_,_,_,front,back = run_plan(x)
            if sum(rectangle_cost(a,b) for _,a,b in front+back) <= cap(n):
                return True
    return False


def verify_two(words):
    for (k,d), word in words.items():
        h,j = k+1,k-d
        p = circle((j,2*k-j))
        replay(p,word)
        marks = [i for i,v in enumerate(p) if (v-h)%len(p) != i]
        assert 0 in marks and h in marks
        cuts = supported_gaps(p,h,word)
        a,b = (cuts[marks.index(i)] for i in (0,h))
        if a[0] and b[1]:
            pair = [(a[0][0],1),(b[1][0],-1)]
        else:
            assert a[1] and b[0]
            pair = [(a[1][0],-1),(b[0][0],1)]
        large = inflated_permutation(p,h,pair)
        assert large == circle((j+3,2*k-j+3))
        replay(large,inflate_word(2*h,h,word,pair))
    for d in range(1,13):
        # At j>=3 the excess of each candidate formula is periodic in j modulo three.
        end = max([k-d for k,dd in words if dd == d]+[3])+6
        for j in range(end+1):
            k = j+d
            if k < 9:
                continue
            if 2*rectangle_cost(j,1)+rectangle_cost(k,k) <= cap(2*k+2):
                continue
            assert any(dd == d and k0 <= k and (k-k0)%3 == 0 for k0,dd in words)


def verify():
    two,three = {},{}
    for line in Path(__file__).with_name("sparse_crossing_words.txt").read_text().splitlines():
        kind,*v = map(int,line.split())
        if kind == 2:
            two[tuple(v[:2])] = v[2:]
        else:
            assert kind == 3
            three[tuple(v[:4])] = v[4:]
    assert len(two) == 19 and len(three) == 24
    verify_two(two)
    remaining = count = 0
    for k in range(9,156):
        for a in range(2*k//3+1):
            for b in range(a,(2*k-a)//2+1):
                g = (a,b,2*k-a-b)
                count += 1
                if fixed_seam(k,g):
                    continue
                remaining += 1
                p = circle(g)
                if not run_seams(p):
                    replay(p,three.pop((k,*g)))
    assert remaining == 2972 and not three

    bounds = []
    for t in range(11):
        row = [0]*3
        for g in product(range(3), repeat=t+1):
            r = sum(g)%3
            row[r] = max(row[r],directional(g,"0"))
        bounds.append(row)
    lower = []
    for f in (1,3,5,7,9,11):
        row = []
        for r in range(3):
            w = max(bounds[a][r]+bounds[f-1-a][r] for a in range(f))
            row.append(max(0,f*(2*w+2*(r!=0)-f*f//4-4)))
        lower.append(max(row))
    assert lower == [0,156,180,294,360,264]
    for f in (4,6,8,10):
        for r in range(3):
            w = max(bounds[a][r]+bounds[f-1-a][r] for a in range(f))
            assert 4*88 >= f*(2*w+2*(r!=0)-f*f//4-4)
    print(f"Verified {count} three-fixed-site gap lists, 43 literal words and all odd-size thresholds.")


if __name__ == "__main__":
    verify()
