"""Verify the finite arithmetic and the seven remaining four-run words."""
from collections import Counter

from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_runs import gather, rectangle
from wrapped4_single_site import turn


def waste(a, c):
    if min(a, c) == 0:
        return 0
    if a == c == 1:
        return 14
    return 2*(a*c % 3)+6*(min(a,c) == 1 and a*c % 3 != 0)


# (middle width, selected fixed sites, complementary fixed sites):
# (cut in the identity list, start rank within its cyclic list of fixed sites).
WITNESSES = {
    (10,1,8): (19,7), (10,1,9): (20,7), (10,1,11): (19,10),
    (10,1,12): (20,10), (11,1,9): (18,7), (11,1,11): (20,7),
    (11,1,12): (18,10),
}


def trace(d, s, t):
    a, c = 1, 2
    b, n = a+d+s, a+d+c+s+t
    sigma = list(range(c+d,c+d+a))+list(range(c,c+d))+list(range(c))+list(range(c+d+a,n))
    x = [(v+b) % n for v in sigma]
    cut, first = WITNESSES[d,s,t]
    h = [(sigma[(i+cut) % n]-cut) % n for i in range(n)]
    fixed = [i for i in range(n) if h[i] == i]
    selected = {i for i,v in enumerate(h) if v>i} | {fixed[(first+i) % len(fixed)] for i in range(s)}
    blocks, low, high = {}, [], []
    i = 0
    while i < n:
        end = i+1
        while end<n and h[end] == h[end-1]+1 and (end in selected) == (i in selected):
            end += 1
        blocks[h[i]] = end-i
        (low if i in selected else high).append(h[i])
        i = end
    front = gather(list(blocks), sorted(low), blocks)
    back = gather(sorted(blocks), high, blocks)
    area = sum(u*v for _,u,v in front+back)
    assert area == b*(n-b)-a*c-d*(c-a) == sum(outgoing_counts(minimum_lift(x)))
    p = [v for j,l,r in front for v in rectangle(l,r,j)]
    q = [v for j,l,r in back for v in rectangle(l,r,j)]
    word = list(shifted(p,cut,n))+list(shifted(undo(q),cut+b,n))
    assert len(word) <= (n*n//4+4)//3
    for v in word:
        turn(x,abs(v)-1,4,1 if v>0 else -1)
    assert x == list(range(n))
    return len(word)


def verify():
    failures = set()
    counts = Counter()
    for a in range(1,34):
        for c in range(a+1,34):
            for d in range(34):
                q = a*c+d*(c-a)
                if q >= 34 or a+c+d <= 12:
                    continue
                for s in range(51):
                    for t in range(51):
                        if not s+t or min(s,t)>5:
                            continue
                        n = a+c+d+s+t
                        b = a+d+s
                        slack = n*n//4-b*(n-b)+q
                        if slack >= 34:
                            continue
                        first = waste(c,s)+waste(a+d+s,t)
                        second = waste(c+t,s)+waste(a+d,t)
                        if waste(a,d)+min(first,second) <= slack+4:
                            counts["rectangle"] += 1
                        else:
                            assert (a,c) == (1,2)
                            failures.add((d,s,t))
    assert failures == WITNESSES.keys()
    for case in sorted(failures):
        print(case, trace(*case))
    print("Direct rectangle cases", counts["rectangle"], "additional words", len(failures))


if __name__ == "__main__":
    verify()
