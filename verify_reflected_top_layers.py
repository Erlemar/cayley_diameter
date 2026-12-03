"""Check the complementary adjacent distance spheres and count their high layers."""
from argparse import ArgumentParser
from collections import Counter, deque
from math import comb

from verify_reflection_energy import radius_bound


def quotient_distances(n):
    identity=tuple(range(n))
    distance={identity:0}
    queue=deque([identity])
    while queue:
        p=queue.popleft()
        depth=distance[p]+1
        for i in range(n):
            j=(i+1)%n
            q=list(p)
            q[i],q[j]=q[j],q[i]
            shift=q[0]
            candidate=tuple((v-shift)%n for v in q) if shift else tuple(q)
            if candidate not in distance:
                distance[candidate]=depth
                queue.append(candidate)
    return distance


def checks(maximum):
    total=0
    for n in range(3,maximum+1):
        f=(n-1)**2//4
        h=(n-1)//2
        table=quotient_distances(n)
        by_radius=Counter()
        gaps=[]
        for p,tau in table.items():
            rho=table[tuple(-y%n for y in p)]
            d=f-rho
            assert 0<=d<=tau
            if tau<=h or d<=(n-5)//3 or radius_bound(n,d)+d<2*h:
                assert d==tau
            if tau>h:
                assert d+tau>=2*h
            if d!=tau:
                gaps.append((d,tau))
            by_radius[rho]+=1
        for d in range((n-5)//3+1):
            assert by_radius[f-d]==comb(n+d-1,d)
        print('Sites',n,'quotient orders',len(table),'first unequal (deficit, distance)',
              min(gaps) if gaps else None,flush=True)
        total+=len(table)
    for n in range(5,33):
        h=(n-1)//2
        for d in range((n-5)//3+1):
            upper=radius_bound(n,d)
            assert upper<=h or upper+d<2*h
    assert 8*(33-5)<9*(33-8)
    print('Literal rotation classes',total,'and all finite cutoff comparisons passed',flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--maximum',type=int,default=9)
    args=parser.parse_args()
    if not __debug__ or args.maximum<3:
        parser.error('Enable assertions and use at least three sites.')
    checks(args.maximum)
