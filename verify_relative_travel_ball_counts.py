"""Count the union of small line-footrule balls with all target rotations at one fixed cut."""
from collections import Counter
from itertools import permutations
from math import comb


def line_ball(n, radius):
    # h open past sources and h open past targets at the current cut.
    states = {(0,0): 1}
    for i in range(n):
        nxt = Counter()
        for (h,a), count in states.items():
            for height, ways in ((h+1,1),(h,2*h+1),(h-1,h*h)):
                if 0<=height<n-i and a+height<=radius:
                    nxt[height,a+height] += ways*count
        states = nxt
    return sum(states.values())


def overlap(n,radius):
    result=0
    for z in range(n):
        # Row z is the unique preimage of n-1. Keep that open row for the last column.
        states={(0,0,0):1}
        for i in range(n):
            nxt=Counter()
            for (h,area,weak), number in states.items():
                distinguished = int(z<i)
                choices=[]
                if i==n-1:
                    if z==i and h==0:
                        choices=[(0,1,1)]
                    elif z<i and h==1:
                        choices=[(0,0,1)]
                elif i==z:
                    choices=[(h+1,1,1),(h,1,h)]
                else:
                    choices=[(h+1,1,1),(h,1,1+h-distinguished),
                             (h,0,h),(h-1,0,h*(h-distinguished))]
                for height, weak_delta, ways in choices:
                    if ways and 0<=height<n-i and area+height<=radius:
                        nxt[height,area+height,weak+weak_delta] += ways*number
            states=nxt
        result+=sum(count for (_,area,weak),count in states.items()
                    if area+weak+z-n<=radius)
    return result


def literal(n,r):
    ball=Counter()
    for v in permutations(range(n)):
        h=sum(max(0,x-i) for i,x in enumerate(v))
        if h<=r:
            y=sum(max(0,(x+1)%n-i) for i,x in enumerate(v))
            sign=(-1)**(sum(x>y for i,x in enumerate(v) for y in v[i+1:])%2)
            ball['one']+=1
            ball['both']+=y<=r
            ball['signed_one']+=sign
            ball['signed_both']+=sign*(y<=r)
    return ball['one'],ball['both'],ball['signed_one'],ball['signed_both']


def signed_overlap(n,r):
    total=0
    for z in range(n):
        # Cofactor of the last column in the matrix of x^area u^weak.
        if z==0:
            up,power,one_x,one_u=1,0,0,n-2
        elif z==n-1:
            up,power,one_x,one_u=2,n-2,0,0
        else:
            up,power,one_x,one_u=2,z-1,1,n-z-2
        for j in range(power+1):
            for k in range(one_x+1):
                for t in range(one_u+1):
                    area=n-1-z+j+k
                    weak=up+power-j+t
                    if area<=r and area+weak+z-n<=r:
                        sign=(-1)**((z+n-1+j+k+t)%2)
                        total+=sign*comb(power,j)*comb(one_x,k)*comb(one_u,t)
    return total


def signed_ball(n,r):
    return sum((-1)**(j%2)*comb(n-1,j) for j in range(min(r,n-1)+1))


def report():
    for n in range(4,9):
        for r in range(5):
            assert (line_ball(n,r),overlap(n,r),signed_ball(n,r),signed_overlap(n,r))==literal(n,r)
    for r in (12,13,14,15,16,17):
        ball=line_ball(21,r)
        inter=overlap(21,r)
        # The distance between centers two or more sites apart is at least 38.
        count=21*(ball-inter)
        sign=21*(signed_ball(21,r)-signed_overlap(21,r))
        assert (count+sign)%2==0
        print(r,'ball',ball,'adjacent-phase overlap',inter,'target union',count,
              'even',(count+sign)//2,'odd',(count-sign)//2,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    report()
