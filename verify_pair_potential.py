"""Check the residue potential for arbitrary orders of moving pairs at a fixed run."""
from itertools import permutations, product
from random import Random

from wrapped4_paired_blocks import doubled, exchange_choice, replay, solve_shifted


def potential(a,c):
    return -((-a*c)%3)


def arc_data(pi):
    """The number of intervening positive arc ends at each positive start."""
    positive=[i for i,v in enumerate(pi) if v>i]
    return {i:sum(i<=pi[j]<pi[i] for j in positive if j<i) for i in positive}


def check_diagram(pi):
    n=len(pi)
    assert all(v!=i for i,v in enumerate(pi))
    inverse=[pi.index(i) for i in range(n)]
    p,q=arc_data(pi),arc_data(inverse)
    through=len(set(p)^set(q))
    crossings=sum(p.values())+sum(q.values())-through
    defect=sum(abs(v-i) for i,v in enumerate(pi))-sum(v>w for i,v in enumerate(pi) for w in pi[i+1:])
    assert 2*defect==n+through+2*crossings
    for rho in range(3):
        a=c=total=0
        for i in range(n):
            if i in p:
                actual=i-sum(j<i and pi[j]<pi[i] for j in p)
                assert actual==c-p[i]
                total+=actual%3
            if i in q:
                actual=i-sum(j<i and inverse[j]<inverse[i] for j in q)
                assert actual==a-q[i]
                total+=(actual+rho)%3
            a+=i in p
            c+=i in q
        assert total<=2*defect+potential(a+rho,c)


def nested(k,rng):
    if k==0:
        return []
    t=rng.randrange(k)
    return [2*t+1,*[v+1 for v in nested(t,rng)],0,
            *[v+2*t+2 for v in nested(k-t-1,rng)]]


def verify():
    for a,c in product(range(3),repeat=2):
        v=potential(a,c)
        assert a+c-2==potential(a+1,c+1)-v
        assert (c-1)%3-2<=potential(a+1,c)-v
        assert (a-1)%3-2<=potential(a,c+1)-v
    assert exchange_choice((1,4,4,1))[0]==6
    cases=0
    for n in range(2,9):
        for p in permutations(range(n)):
            if all(v!=i for i,v in enumerate(p)):
                check_diagram(p)
                cases+=1
    rng=Random(211170)
    paths=0
    for k in range(1,21):
        for g in (1,3,5,7,13):
            m=2*k+g
            if m<6:
                continue
            for trial in range(6):
                body=nested(k,rng)
                if trial%2:
                    body=rng.sample(range(2*k),2*k)
                    while any(v==i for i,v in enumerate(body)):
                        rng.shuffle(body)
                pi=list(range(g))+[v+g for v in body]
                positive=sum(v>i for i,v in enumerate(body))
                width=max(2*positive+1,min(m,2*(positive+g)-1))
                coarse=[(v+width//2)%m for v in pi]
                word,b,q,run=solve_shifted(coarse)
                assert b==width and run==g
                assert replay([(v+1)%(2*m) for v in doubled(coarse)],word,True)==list(range(2*m))
                assert len(word)<=(m*m+4)//3
                paths+=1
    print('Verified the three transitions at all nine states,',cases,
          'complete diagrams and',paths,'physical sorting paths.')


if __name__=='__main__':
    verify()
