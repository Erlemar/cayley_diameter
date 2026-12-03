"""Count low adjacent-rotation defect sums from connected doubled chord diagrams."""
from collections import Counter
from itertools import permutations
from math import comb, factorial

from verify_rotation_phase_localization import chord_data


def connected_components(n,crossings):
    parent=list(range(n))
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    for i,j in crossings:
        parent[root(i)]=root(j)
    return len({root(i) for i in range(n)})


def cores():
    result=Counter()
    for n in range(1,8):
        for p in permutations(range(n)):
            edges,degree,g=chord_data(p)
            groups=connected_components(n,edges)
            assert n-groups<=2*g
            if groups==1 and g<=3:
                result[n,g]+=1
    assert result=={(1,0):1,(3,1):1,(4,2):2,(5,2):5,(5,3):7,(6,3):28,(7,3):35}
    return result


def distributions(limit):
    # Corteel's weighted Motzkin recurrence with the nesting and weak-excedance variables set to one.
    current={(0,0):1}
    records={0:[1,0,0,0]}
    for n in range(1,limit+1):
        after=Counter()
        for (h,g),v in current.items():
            after[h+1,g]+=v
            for j in range(4-g):
                after[h,g+j]+=v*((j<=h)+(j<h))
                if h:
                    after[h-1,g+j]+=v*max(0,min(j,h-1)-max(0,j-h+1)+1)
        current=after
        records[n]=[after[0,g] for g in range(4)]
    return records


def choose(n,k):
    return comb(n,k) if 0<=k<=n else 0


def moment(n,parts):
    # Each nontrivial entry is (chords in a connected component, number of such components).
    singles=n-sum(size*count for size,count in parts)
    if singles<0:
        return 0
    groups=singles+sum(count for _,count in parts)
    denom=factorial(2*n+1-groups)*factorial(singles)
    for _,count in parts:
        denom*=factorial(count)
    return factorial(2*n)//denom


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    values=cores()
    print('Connected core counts',sorted(values.items()),flush=True)
    data=distributions(80)
    for n,row in data.items():
        second=2*choose(2*n,n-4)+(n+5)*choose(2*n,n-5)//2
        third=7*moment(n,[(5,1)])+28*moment(n,[(6,1)])+35*moment(n,[(7,1)])
        third+=2*moment(n,[(3,1),(4,1)])+5*moment(n,[(3,1),(5,1)])+moment(n,[(3,3)])
        assert third==(7*choose(2*n,n-5)+(2*n+16)*choose(2*n,n-6)
                       +5*n*choose(2*n,n-7)+(n-7)*(n-8)*choose(2*n,n-7)//6)
        assert row==[comb(2*n,n)//(n+1),choose(2*n,n-3),second,third]
    print('One fixed 21-site phase at scores 0, 1, 2 and 3',*data[21],flush=True)
