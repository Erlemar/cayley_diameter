"""Check the conjectured cap after an arbitrary transposition of a modular affine board."""
from gzip import open as gzip_open
from math import gcd
from pathlib import Path

from verify_interval_target_extrema import fast_defect
from verify_modular_affine import base_defect, turn


def board(n, a, c, d):
    p = bytearray((a*i+c)%n for i in range(n))
    p[0], p[d] = p[d], p[0]
    return bytes(p)


def equivalent(n, a, c, d):
    """Normalize the exchanged sites under dihedral conjugation and inversion."""
    forms = set()
    ai = pow(a,-1,n)
    for mult, offset, first, second in ((a,c,0,d),(ai,-ai*c,c,c+a*d)):
        for orientation in (1,-1):
            u, v = orientation*first, orientation*second
            for start, end in ((u,v),(v,u)):
                gap = (end-start)%n
                if gap<=n//2:
                    # Conjugate by a translation so the first site is zero.
                    new_offset = (orientation*offset+(mult-1)*start)%n
                    forms.add((n,mult,new_offset,gap))
    return forms


def adjacent_price(p):
    n = len(p)
    displacements = sorted((v-i)%n for i,v in enumerate(p))
    lowered = sum(displacements)//n
    width = displacements[n-lowered-1]
    q = fast_defect([(v-width)%n for v in p])
    distance = width*(n-width)-q
    upper = min((9*distance+16*n+204)//27,
                (45*distance+67*n+1046+13*abs(2*width-n))//135)
    return upper-(upper-distance)%2


def word_cases():
    remaining = set()
    raw = misses = 0
    for n in range(21,240):
        top = n*n//4
        cap = (top+4)//3
        for a in range(2,n-1):
            if gcd(n,a)!=1:
                continue
            q = base_defect(n,a)
            if (9*(top-q+n-1)+16*n+204)//27<=cap:
                continue
            for d in range(1,n//2+1):
                if (9*(top-q+2*d-1)+16*n+204)//27<=cap:
                    continue
                for c in range(n):
                    raw += 1
                    if adjacent_price(board(n,a,c,d))>cap:
                        misses += 1
                        remaining.add(min(equivalent(n,a,c,d)))
    survivors = sorted(case for case in remaining if
                       all(adjacent_price(board(*p))>(p[0]*p[0]//4+4)//3
                           for p in equivalent(*case)))
    print('Rooted estimates',raw,'above target',misses,'word classes',len(survivors),flush=True)
    return survivors


def check_symmetries():
    count = 0
    for n in range(5,14):
        for a in range(1,n):
            if gcd(n,a)!=1:
                continue
            for d in range(1,n//2+1):
                for c in range(n):
                    p = board(n,a,c,d)
                    inverse = bytes(p.index(i) for i in range(n))
                    full = {bytes((s*(q[(s*i+k)%n]-k))%n for i in range(n))
                            for q in (p,inverse) for s in (1,-1) for k in range(n)}
                    forms = equivalent(n,a,c,d)
                    assert all(board(*form) in full and equivalent(*form)==forms for form in forms)
                    count += 1
    print('Independently checked symmetry classes of rooted inputs',count,flush=True)


def verify():
    check_symmetries()
    cases = word_cases()
    path = Path(__file__).with_name('modular_affine_swap_words.txt.gz')
    total = 0
    with gzip_open(path,'rt') as words:
        for case, line in zip(cases,words,strict=True):
            n,a,c,d,*w = map(int,line.split())
            assert (n,a,c,d)==case and len(w)<=(n*n//4+4)//3
            p = board(*case)
            for m in w:
                p = turn(p,m)
            assert p==bytes(range(n)),case
            total += len(w)
    assert 9*(240**2-24*1661) >= 24*(16*240+204+9*(240-1))
    assert 9*(2*240+1) >= 24*(16+9)
    print('Explicit wrapped words',len(cases),'physical four-turns',total,'analytic tail from 240.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    verify()
