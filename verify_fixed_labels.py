"""Check the adjacent-distance fixed-point bound and the one-short-jump certificates."""

from collections import deque

from wrapped4_general import minimum_lift, outgoing_counts, shifted
from wrapped4_runs import rectangle
from wrapped4_single_site import turn


def crossing_defect(p):
    n = len(p)
    right = [i for i,v in enumerate(p) if i < v]
    left = [i for i,v in enumerate(p) if i > v]
    crossings = sum(i < j < p[i] < p[j] for i in right for j in right)
    crossings += sum(p[i] < p[j] < i < j for i in left for j in left)
    double_left = sum(p[p[i]] < p[i] for i in left)
    return len(right) + crossings + double_left


def adjacent_ball(n):
    root = tuple(range(n))
    distance = {root: 0}
    queue = deque([root])
    while queue:
        p = queue.popleft()
        for i in range(n):
            y = list(p)
            j = (i+1) % n
            y[i],y[j] = y[j],y[i]
            y = tuple(y)
            if y not in distance:
                distance[y] = distance[p]+1
                queue.append(y)
    return distance


def check_distances():
    checked = 0
    for n in range(2,9):
        T = n*n//4
        for p,d in adjacent_ball(n).items():
            inv = sum(a>b for i,a in enumerate(p) for b in p[i+1:])
            assert crossing_defect(p) == sum(abs(i-v) for i,v in enumerate(p))-inv
            f = sum(i==v for i,v in enumerate(p))
            assert f == n or d <= T-(f*f+3)//4
            w = minimum_lift(p)
            b = max(v-i for i,v in enumerate(w))
            relative = [(v-b) % n for v in p]
            assert d == b*(n-b)-crossing_defect(relative)
            checked += 1
    for n in range(4,101,2):
        for h in range(n//2):
            half = n//2
            x = [i if i%half < h else (i+half)%n for i in range(n)]
            assert sum(outgoing_counts(minimum_lift(x))) == half*half-h*h
    return checked


def local_interchanges():
    """Every touching or immediately neighboring product has length at most four."""
    n=8
    root=tuple(range(n))
    short={root: ()}
    queue=deque([root])
    while queue:
        p=queue.popleft()
        if len(short[p]) == 4:
            continue
        for s in range(n-3):
            for sg in (1,-1):
                y=list(p)
                turn(y,s,4,sg)
                y=tuple(y)
                if y not in short:
                    short[y]=short[p]+(sg*(s+1),)
                    queue.append(y)
    for offset in range(-4,3):
        for sign in (1,-1):
            found=False
            for s in range(n-1):
                start=s+offset
                if not 0 <= start <= n-4:
                    continue
                p=list(root)
                p[s],p[s+1]=p[s+1],p[s]
                turn(p,start,4,sign)
                found |= tuple(p) in short
            assert found


def island_word(g):
    s = g%3
    if s not in (0,1):
        raise ValueError("The exceptional offset has g congruent to zero or one")
    n=2*g+8
    t=g-s
    # A, u, U, B, v, V -> A, u, B, v, V, U. Capital U,V have t sites.
    word = rectangle(t,4+g,4+s)
    core = (2,-4,5,-4,-3) if s==0 else (2,3,5,3,-6,7,-6,5)
    word += list(core)
    # A, v, B, u, V, U -> A, v, V, B, u, U.
    word += rectangle(4+s,t,4+s)
    return [m for m in shifted(word,0,n)]


def check_islands():
    tested=0
    for g in range(1,90):
        if g%3 == 2:
            continue
        b=g+4
        n=2*b
        x=list(range(n))
        x[:4]=[0,2,1,3]
        x[b:b+4]=list(reversed(range(b,b+4)))
        for i in range(4,b):
            x[i],x[i+b]=x[i+b],x[i]
        w=island_word(g)
        for m in w:
            turn(x,abs(m)-1,4,1 if m>0 else -1)
        assert x==list(range(n)) and len(w) <= (b*b+4)//3
        tested+=1
    return tested


if __name__ == "__main__":
    n=check_distances()
    local_interchanges()
    print(f"{n} adjacent distances, 14 local products, {check_islands()} full island words")
