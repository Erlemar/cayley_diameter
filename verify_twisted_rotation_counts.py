"""Bound the number of triple patterns whose preparation can exceed their rotation allowance."""
from fractions import Fraction
from math import factorial

from verify_overlapping_bin_presort import automaton, preparations, transition_tables


def check():
    words=preparations()
    initial,fees=transition_tables(words)
    edges,ending=automaton(initial,fees,words)
    p,q=33,25
    height=max(d for row in edges for _,d in row)
    assert height==4
    scale=q**(2*height)
    weights=[[(j,p**(2*d)*q**(2*(height-d))) for j,d in row] for row in edges]
    def multiply(v):
        return [sum(w*v[j] for j,w in row) for row in weights]
    h=[1]*len(edges)
    for _ in range(16):
        h=multiply(h)
    upper=Fraction(13967,1000)
    assert all(u*upper.denominator<scale*v*upper.numerator for u,v in zip(multiply(h),h))
    arc=Fraction(p**3+q**3,p**3-q**3)
    assert arc*upper<Fraction(32852,10000)**3
    print('Weighted preparation growth below',upper,'per bin and joint growth below 3.2852 per physical site.')
    # Sum over the 36 possible first two orders, then propagate the ending
    # costs backward for the remaining m-2 letters. All multiplications are integral.
    end_max=max(ending)
    values=[p**(2*d)*q**(2*(end_max-d)) for d in ending]
    denom=q**(2*end_max)
    for m in range(2,101):
        if m in (30,50,100):
            probability=m*arc**m*Fraction(sum(values[:36]),denom*factorial(m)*6**m)
            power=0
            while probability<Fraction(1,10**power):
                power+=1
            print('Bins',m,'fraction outside the all-rotations criterion less than 10^-'+str(power-1))
        values=multiply(values)
        denom*=scale


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    check()
