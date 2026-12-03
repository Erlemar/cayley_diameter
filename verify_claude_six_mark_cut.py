"""Generate six-mark half-turn cases and check certificates for all internal orders."""

import argparse
from collections import Counter
from itertools import combinations, permutations, product
import json
from math import comb
from pathlib import Path

from verify_marked_live_halves import omega, rectangle, replay


F, G = 6, 7
TABLE_514 = {
    4: (42, 42, 42, 41, 43, 41),
    5: (51, 48, 48, 50, 52, 50),
    6: (60, 60, 60, 59, 58, 59),
}


def cap(n):
    return (n*n+15)//12


def line(r):
    return (comb(r,2)+4)//3


def colors(n, marks):
    if len(marks) != 6 or list(marks) != sorted(set(marks)) or not (0 <= marks[0] and marks[-1] < n):
        raise ValueError("Expected six increasing distinct mark positions in [0,N).")
    r = (n-6)//2
    source = [None]*n
    for i,z in enumerate(marks):
        source[z] = i
    live_seen = 0
    for i in range(n):
        if source[i] is None:
            source[i] = F if live_seen < r else G
            live_seen += 1
    target = [None]*n
    for i,c in enumerate(source):
        target[(i+n//2)%n] = G if c == F else F if c == G else c
    return source, target


def uniform_exits(n, marks):
    source, _ = colors(n, marks)
    t = n//2
    weights = [int(c == F)-int(c == G) for c in source]
    difference = sum(weights[:t])
    best = abs(difference)
    for i in range(t-1):
        difference += weights[i+t]-weights[i]
        best = max(best, abs(difference))
    return t-best


def cut_reason(n, h):
    if h <= 3:
        return "equation_558"
    t = n//2
    for j in range(4,h+1):
        if t < max(3*j,j+6) or (t*t-t+TABLE_514[j][n%6])//3 > cap(n):
            return None
    return "equation_514"


def packet_gather(sites, start):
    """Describe stable moves of maximal consecutive packets to the packed interval."""
    groups = []
    for i,site in enumerate(sites):
        travel = start+i-site
        if groups and groups[-1][2] == travel:
            left, width, _ = groups[-1]
            groups[-1] = left,width+1,travel
        else:
            groups.append((site,1,travel))
    return ([(i,w,d) for i,w,d in reversed(groups) if d>0]
            + [(i,w,d) for i,w,d in groups if d<0])


def endpoint_groups(n, marks):
    t = n//2
    return (packet_gather([z-n for z in marks[3:]]+list(marks[:3]),-3),
            packet_gather([z-t for z in marks],-3))


def group_price(groups):
    return sum((w*abs(d)+omega(w,abs(d)))//3 for _,w,d in groups)


def gather_word(n,groups):
    word = []
    for site,width,d in groups:
        if d > 0:
            word.extend(rectangle(site,width,d,n))
        else:
            word.extend(rectangle(site+d,-d,width,n))
    return word


def candidate(n, marks):
    src,dst = endpoint_groups(n,marks)
    return dict(n=n,marks=list(marks),source_word=gather_word(n,src)+rectangle(-3,3,3,n),
                target_word=gather_word(n,dst))


def validate(record):
    n, marks = record["n"],record["marks"]
    if type(n) is not int or n < 18 or n % 2 or any(type(z) is not int for z in marks):
        raise ValueError("Expected an even N >= 18 and integer marks.")
    source,target = colors(n,marks)
    u,v = record["source_word"],record["target_word"]
    for w in (u,v):
        if any(type(g) is not int or not 1 <= abs(g) <= n for g in w):
            raise ValueError("Illegal signed four-window start.")
    end = replay(source,u)
    if replay(target,v) != end:
        raise ValueError("Source and target colors or individual mark names disagree.")
    for c in (F,G):
        if sum(end[i] == c and end[i-1] != c for i in range(n)) != 1:
            raise ValueError("A live group does not fill one circular interval.")
    cost = len(u)+len(v)+2*line((n-6)//2)
    if cost > cap(n):
        raise ValueError(f"Cost {cost} exceeds cap {cap(n)}.")
    return cost


def mark_range(n, start, stop):
    """Lexicographic ranks, unranking the first mask of each shard directly."""
    if not 0 <= start <= stop <= comb(n,6):
        raise ValueError("Invalid half-open rank range.")
    if start == stop:
        return
    marks = []
    rank = start
    for slot in range(6):
        j = marks[-1]+1 if marks else 0
        while True:
            count = comb(n-1-j,5-slot)
            if rank < count:
                break
            rank -= count
            j += 1
        marks.append(j)
    for i in range(start, stop):
        yield i,tuple(marks)
        for j in reversed(range(6)):
            if marks[j] < n-6+j:
                first = marks[j]+1
                marks[j:] = range(first,first+6-j)
                break


def scan(n,start,stop,emit):
    stats = Counter()
    survivors = Counter()
    for rank,marks in mark_range(n,start,stop):
        h = uniform_exits(n,marks)
        reason = cut_reason(n,h)
        if reason is None:
            su,sv = endpoint_groups(n,marks)
            if 3+group_price(su)+group_price(sv)+2*line((n-6)//2) <= cap(n):
                validate(candidate(n,marks))
                reason = "packet_words"
            else:
                reason = "to_search"
                survivors[h] += 1
                if emit:
                    print(json.dumps(dict(n=n,rank=rank,marks=marks,h=h)))
        stats[reason] += 1
    if not emit:
        print(json.dumps(dict(n=n,start=start,stop=stop,counts=stats,
                              to_search_by_exits=survivors),sort_keys=True))


def pilot():
    """The 56 h=6 placements at N=22, grouped by explicit circle isometries."""
    n = 22
    expected = {marks for marks in combinations(range(n),6) if uniform_exits(n,marks) == 6}
    seen = set()
    for marks in sorted(expected):
        if marks in seen:
            continue
        source,target = colors(n,marks)
        images = {}
        for sense,initial_offset in ((1,0),(-1,13)):
            for swap in (False,True):
                offset = (initial_offset + 8*swap) % n
                positions = [(offset+sense*i)%n for i in range(n)]
                new_marks = tuple(sorted(positions[z] for z in marks))
                actual = colors(n,new_marks)
                rename = {i:new_marks.index(positions[z]) for i,z in enumerate(marks)}
                rename[F],rename[G] = (G,F) if swap else (F,G)
                for before,after in zip((source,target),actual):
                    assert all(after[positions[i]] == rename[c] for i,c in enumerate(before))
                assert new_marks in expected and uniform_exits(n,new_marks) == 6
                images.setdefault(new_marks, dict(marks=new_marks,sense=sense,offset=offset))
        assert seen.isdisjoint(images)
        seen.update(images)
        yield dict(n=n,marks=marks,members=list(images.values()))
    assert seen == expected


def controls():
    n = 10
    all_marks = list(combinations(range(n),6))
    assert list(mark_range(n,71,109)) == list(enumerate(all_marks))[71:109]
    for marks in all_marks:
        source,_ = colors(n,marks)
        f = [i for i,c in enumerate(source) if c==F]
        g = [i for i,c in enumerate(source) if c==G]
        maximum = [0]*n
        for gf,fg in product(permutations(g),permutations(f)):
            relative = list(range(n))
            for i,x in zip(f+g,gf+fg):
                relative[i] = x
            for k in range(n):
                arc = set((k+j)%n for j in range(n//2))
                maximum[k] = max(maximum[k],sum(relative[i] in arc for i in arc))
        assert min(maximum) == uniform_exits(n,marks)
    sample = candidate(22,(1,2,3,10,11,12))
    assert (len(sample["source_word"]),len(sample["target_word"])) == (13,8)
    assert uniform_exits(22,sample["marks"]) == 4 and validate(sample) == 41
    classes = list(pilot())
    assert Counter(len(c["members"]) for c in classes) == {2:4,4:12}
    print("All 210 small placements passed. The 22-site certificate costs 13+8+10+10=41. The pilot has 16 representatives for 56 h=6 placements.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="action",required=True)
    subs.add_parser("check")
    subs.add_parser("example")
    subs.add_parser("pilot")
    verify = subs.add_parser("verify")
    verify.add_argument("certificate",type=Path)
    for name in ("census","cases"):
        sub = subs.add_parser(name)
        sub.add_argument("n",type=int,choices=range(22,111,2),metavar="N")
        sub.add_argument("--start",type=int,default=0)
        sub.add_argument("--stop",type=int)
    opt=parser.parse_args()
    if opt.action == "check":
        controls()
    elif opt.action == "example":
        print(json.dumps(candidate(22,(1,2,3,10,11,12))))
    elif opt.action == "pilot":
        for row in pilot():
            print(json.dumps(row))
    elif opt.action == "verify":
        print("Verified universal cost",validate(json.loads(opt.certificate.read_text())))
    else:
        scan(opt.n,opt.start,comb(opt.n,6) if opt.stop is None else opt.stop,opt.action=="cases")


if __name__ == "__main__":
    main()
