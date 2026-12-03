"""Price both boundary choices for two through six outgoing labels in a balanced cut."""
from collections import deque
from functools import lru_cache
from itertools import combinations, permutations
import subprocess
import sys

from verify_one_offset_intervals import linear_radius, target


@lru_cache(None)
def prices(w,r):
    root = tuple(range(r))
    dist = {root:0}
    queue = deque([root])
    while queue:
        state = queue.popleft()
        for start in range(w-3):
            for direction in (1,-1):
                following = tuple(start+(x-start+direction)%4 if start<=x<start+4 else x
                                  for x in state)
                if following not in dist:
                    dist[following] = dist[state]+1
                    queue.append(following)
    return dist


@lru_cache(None)
def profiles(w,r,increasing):
    dist = prices(w,r)
    orders = list(permutations(range(r)))
    placements = combinations(range(w),r) if increasing else permutations(range(w),r)
    table = set()
    for p in placements:
        left, right = [], []
        for order in orders:
            q = tuple(p[i] for i in order)
            left.append(dist[q])
            right.append(dist[tuple(w-1-i for i in reversed(q))])
        table.add((tuple(left),tuple(right)))
    return table


def joint_price(a,b,r):
    best = 0
    for x,y in profiles(a,r,True):
        for s,t in profiles(b,r,False):
            first = min(i+j for i,j in zip(y,s))
            second = min(i+j for i,j in zip(x,t))
            best = max(best,first+second)
    return best


def rectangle_price(r):
    square = r*r
    return square//3+square%3


def constants(packet,r):
    base = max(3*r,r+6)
    ends = {}
    for w in range(base,base+4):
        out = subprocess.run([packet,'--two-ends',str(r),str(w)],check=True,
                             text=True,capture_output=True).stdout.split()
        assert out[:3]==['ends',str(r),str(w)]
        ends[w] = tuple(map(int,out[3:]))
    result = [None]*6
    for n in range(2*base,2*base+6):
        a,b = n//2,(n+1)//2
        x,y = ends[a]
        s,t = ends[b]
        cost = min(x+t,y+s)
        if r<=3:
            specific = joint_price(a,b,r)
            assert specific<=cost
            cost = specific
        cap = rectangle_price(r)+linear_radius(a-r)+linear_radius(b-r)+cost
        result[n%6] = 3*cap-(n*n//4-a)
    return result


def main(packet):
    for r in range(2,7):
        c = constants(packet,r)
        base = 2*max(3*r,r+6)
        high = 2*max(c)+2
        failures = [n for n in range(base,high) if (n*n//4-n//2+c[n%6])//3>target(n)]
        print(f'{r} marks: constants {c}; last size exceeding the cap {max(failures)}.',flush=True)
        if r==2:
            assert c==[24,24,24,23,25,23] and max(failures)==40


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Pass the executable built from linear_packet.cpp.')
    main(sys.argv[1])
