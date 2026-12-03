"""Signed permutations with specified cyclic displacements, via the determinant of a circulant."""
from collections import Counter
from functools import cache
from itertools import permutations,product
from math import factorial,prod


@cache
def signed_coefficient(h):
    """Return the even count minus the odd count for an absolute histogram."""
    n=len(h)
    assert min(h)>=0 and sum(h)==n
    base=max(range(n),key=h.__getitem__)
    indices=[j for j in range(n) if h[j] and j!=base]
    shifts=tuple((j-base)%n for j in indices)
    target=tuple(h[j] for j in indices)
    # Euler derivative of log(det(I+M)). Only identity shifts have nonzero trace.
    factors=[]
    for beta in product(*(range(x+1) for x in target)):
        k=sum(beta)
        if k and sum(x*y for x,y in zip(beta,shifts))%n==0:
            factor=(-1)**(k-1)*n*factorial(k)//prod(factorial(x) for x in beta)
            factors.append((beta,factor))
    @cache
    def coefficient(alpha):
        degree=sum(alpha)
        if not degree:return 1
        total=sum(factor*coefficient(tuple(x-y for x,y in zip(alpha,beta)))
                  for beta,factor in factors if all(y<=x for x,y in zip(alpha,beta)))
        assert total%degree==0
        return total//degree
    return (-1)**(base*(n-1))*coefficient(target)


def controls():
    for n in range(2,9):
        signed=Counter()
        for p in permutations(range(n)):
            h=[0]*n
            for i,x in enumerate(p):h[(x-i)%n]+=1
            odd=sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
            signed[tuple(h)]+=1-2*odd
        for h,value in signed.items():assert signed_coefficient(h)==value
    print('Circulant determinant coefficients match every signed histogram through eight sites.',flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    controls()
