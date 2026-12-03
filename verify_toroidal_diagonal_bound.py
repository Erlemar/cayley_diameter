"""Check the rotation-defect identities, the diagonal criterion and the toroidal queens extrema."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
from math import cos, gcd, pi, sin, sqrt
import os
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_fixed_label_bound import q_value


def rotations(p):
    n=len(p)
    return [q_value([(v+t)%n for v in p]) for t in range(n)]


def check_board(p):
    n=len(p)
    top=n*n//4
    q=rotations(p)
    mirrored=rotations([(-v)%n for v in p])
    assert 6*(sum(q)+sum(mirrored))==n*(n*n+3*n-4)
    g=[t*(n-t) for t in range(n)]
    offsets=[(v-i)%n for i,v in enumerate(p)]
    for t in range(n):
        assert n*q[t]-sum(q)==sum(g[(r+t)%n] for r in offsets)-sum(g)
    minus=n-len(set(offsets))
    plus=n-len({(v+i)%n for i,v in enumerate(p)})
    limit=Fraction(n*n+3*n-4,6)-(top//2-(n%4==0))-Fraction(top*(minus+plus),n)
    assert min(q)>=limit


def check_queens(n):
    full=(1<<n)-1
    halves=n//2
    top=halves*(halves+1)
    smallest=top//2
    largest=top-halves-(n*n-1)//24
    low={tuple(a*i%n for i in range(n)) for a in (2,(n+1)//2)}
    high={tuple(-a*i%n for i in range(n)) for a in (2,(n+1)//2)}
    p=[0]*n
    values=Counter()
    def place(i,used,rising,falling,q):
        if i==n:
            d=top-q
            assert smallest<=d<=largest
            assert (d==smallest)==(tuple(p) in low) and (d==largest)==(tuple(p) in high)
            values[d]+=1
            return
        free=full&~(used|rising|falling)
        while free:
            site=free&-free
            free-=site
            x=site.bit_length()-1
            p[i]=x
            a=rising|site
            b=falling|site
            place(i+1,used|site,((a<<1)&full)|(a>>(n-1)),(b>>1)|((b&1)<<(n-1)),
                  q+abs(x-i)-(used>>(x+1)).bit_count())
    place(1,1,2,1<<(n-1),0)
    assert values[smallest]==len(low) and values[largest]==len(high)
    print('Toroidal circle',n,'labeled boards',n*sum(values.values()),
          'adjacent range',smallest,largest,flush=True)


def physical_ranges():
    open_ranges={}
    for n in range(11,102,2):
        if gcd(n,6)!=1:
            continue
        h=n//2;top=h*(h+1);cap=(top+4)//3
        q0=h+(n*n-1)//24
        # Both endpoints already have the affine certificate (605).
        left=[]
        for q in range(q0+1,top//2):
            d=top-q
            cost=min((9*d+16*n+204)//27,(45*d+67*n+1059)//135)
            cost-=(cost-d)%2
            if n>=21 and cost>cap:
                left.append(q)
        if left:
            open_ranges[n]=[(min(q for q in left if q%2==p),max(q for q in left if q%2==p))
                            for p in range(2)]
    assert open_ranges=={23:[(34,50),(35,47)],25:[(40,54),(39,51)],
                         29:[(50,60),(51,57)],31:[(56,62),(57,59)]}
    assert 45*(18+(37**2-1)//24)>67*37+789
    assert 45*Fraction(2*37+12,24)>67
    # The coefficient of n in the unrounded upper bound from (312) is positive
    # after paying the missing-diagonal allowance, at the smallest stated size.
    for n in range(86,300):
        d=n//6-5
        lower=Fraction(n*n,24)+Fraction(n,2)-Fraction(2,3)-Fraction(n*d,4)
        assert lower>=Fraction(67*n+1059,45)-2
    print('Physical finite residuals, even and odd Q',open_ranges,flush=True)


def two_frequencies():
    total=Fraction(4,27)
    c=(float(total)-1/(3*pi*sqrt(3)))/3
    b=float(total)-c
    assert b>0 and c>0
    for i in range(10001):
        x=i/20000
        polynomial=1/54+b*cos(2*pi*x)+c*cos(4*pi*x)
        assert polynomial+1e-14>=x*x-x+1/6
    for epsilon,n0 in ((Fraction(0),234),(Fraction(1,256),306),
                       (Fraction(1,128),449),(Fraction(1,100),615)):
        coeff=Fraction(1,216)-8*epsilon/27
        def reserve(n):
            return coeff*n*n-Fraction(89*n,90)-Fraction(969,45)-Fraction(1,3)
        assert reserve(n0)>=0>reserve(n0-1)
        assert 2*coeff*n0>Fraction(89,90)
    print('The first two diagonal harmonics suffice from 234, 306, 449 and 615 at the stated tolerances.')


def harmonic_windows():
    cutoffs={3:(234,449),4:(64,71),5:(51,54),6:(46,49),7:(43,46),9:(41,43)}
    for m in range(2,18):
        c0=1/(6*m*m)
        coefficients=[]
        for k in range(1,m):
            angle=pi*k/m
            coefficients.append(((1-k/m)/sin(angle)**2+cos(angle)/(pi*sin(angle)))/m**2)
        assert min(coefficients)>0 and abs(sum(coefficients)+c0-1/6)<1e-13
        def polynomial(x):
            return c0+sum(c*cos(2*pi*k*x) for k,c in enumerate(coefficients,1))
        for j in range(m):
            x=j/m
            assert abs(polynomial(x)-(x*x-x+1/6))<1e-13
            if j:
                slope=-sum(2*pi*k*c*sin(2*pi*k*x) for k,c in enumerate(coefficients,1))
                assert abs(slope-(2*x-1))<1e-12
        for j in range(1501):
            x=j/3000
            assert polynomial(x)+1e-13>=x*x-x+1/6
        if m in cutoffs:
            for u,start in zip((Fraction(0),Fraction(1,128)),cutoffs[m]):
                a=Fraction(1,24)-(1+(m*m-1)*u)/(3*m*m)
                def reserve(n):
                    return a*n*n-Fraction(89*n,90)-Fraction(328,15)
                assert reserve(start)>=0>reserve(start-1)
                assert 2*a*start>Fraction(89,90)
    assert [n for n in range(37,51) if gcd(n,6)==1]==[37,41,43,47,49]
    print('Verified the positive Bernoulli majorants and exact integer cutoffs for the multi-frequency test.')


def verify_at_23(directory):
    expected={11:'d9d000b2eebebe42732233ca7c7d3f9eacb57fd0a79f45608332c811e84035f4',
              12:'846153dea0580f0c4f3f011a0d67a366e3a0af015542415fd690d4937f0a9799'}
    for width,digest in expected.items():
        table=directory/f'w4_port_{width}_0.bin'
        if table.exists():
            actual=sha256()
            with table.open('rb') as source:
                for chunk in iter(lambda:source.read(8<<20),b''):actual.update(chunk)
            assert actual.hexdigest()==digest,table
    with TemporaryDirectory() as tmp:
        native=Path(tmp)/'queens'
        source=Path(__file__).with_name('verify_toroidal_queens_23.cpp')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',source,'-o',native],check=True)
        subprocess.run([native,directory.resolve()],check=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--twentythree',type=Path,metavar='LINE_TABLE_DIRECTORY',
                        help='replay the 23-site physical certificate, rebuilding any missing line table')
    args=parser.parse_args()
    if args.twentythree is not None:
        verify_at_23(args.twentythree)
        return
    for n in range(3,9):
        for tail in permutations(range(1,n)):
            check_board((0,*tail))
    rng=Random(791)
    for n in range(9,42):
        for _ in range(8):
            p=list(range(n));rng.shuffle(p);check_board(p)
    for n in (5,7,11,13,17,19):
        check_queens(n)
    physical_ranges()
    two_frequencies()
    harmonic_windows()


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    main()
