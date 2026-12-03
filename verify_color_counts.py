"""Rational certificates for the growth rates of remaining two-color candidates."""

from fractions import Fraction
from math import lcm

from wrapped4_color_reduction import word_census


def append(run, bit):
    """Remember one or two remaining equal letters after deleting disjoint triples."""
    if run == 2+2*bit:
        return 0,1
    if run == 1+2*bit:
        return 2+2*bit,0
    return 1+2*bit,0


def potential(t, eigenvalue, fixed):
    """Construct an integer positive super-eigenvector for all path heights."""
    height_cap = 7
    rows = []
    for h in range(height_cap+1):
        for i in range(5):
            for j in range(5):
                edges = []
                for a,b in ((0,0),(0,1),(1,0),(1,1)):
                    if h == 0 and (a,b) != (0,0) and (not fixed or (a,b) != (0,1)):
                        continue
                    row,x = append(i,a)
                    col,y = append(j,b)
                    new_height = min(height_cap,h+1-a-b)
                    state = 25*new_height+5*row+col
                    edges.append((state,t**(h+x+y)/eigenvalue))
                den = lcm(*(w.denominator for _,w in edges))
                rows.append((den,[(state,int(w*den)) for state,w in edges]))
    weights = [1]*len(rows)
    for step in range(20000):
        following = []
        for previous,(den,edges) in zip(weights,rows):
            total = sum(weights[k]*c for k,c in edges)
            following.append(max(previous,(total+den-1)//den))
        if following == weights:
            break
        weights = following
    else:
        raise ArithmeticError("The potential has not stabilized")
    for v,(den,edges) in zip(weights,rows):
        assert sum(weights[k]*c for k,c in edges) <= v*den
    # Extend the top row by identical weights at every higher height.
    assert set(weights[-25:]) == {1} and 4*t**(height_cap+1) <= eigenvalue
    return max(weights),step


def main():
    for fixed,t,lam,rate in (
        (False,Fraction(7,40),Fraction(29331,50000),Fraction(15,8)),
        (True,Fraction(71,200),Fraction(5891,5000),Fraction(47,20)),
    ):
        maximum,steps = potential(t,lam,fixed)
        assert lam**3 < rate**3*t**2
        print(f"Fixed sites {fixed}, maximum potential {maximum}, {steps} iterations, rate < {rate}.")
    s = Fraction(9,20)
    phi_upper = Fraction(16181,10000)
    assert phi_upper**2-phi_upper-1 > 0 and s*phi_upper < 1
    assert (1+s**3)**4*phi_upper**3/s < Fraction(239,125)**4
    print("One-spare exponential rate < 1.912.")
    for n in (100,200,500,1000):
        three_cap = 3*((n*n//4+4)//3)
        slack = n//2+three_cap-n*n//4
        least_core = 3*(slack//2+1)-40
        tail = sum(word_census(n-1)[max(0,least_core):])
        fraction = min(Fraction(1),Fraction(3*tail,2**n))
        print(f"{n} sites, necessary length >= {least_core}, fraction <= {float(fraction):.8g}")


if __name__ == "__main__":
    main()
