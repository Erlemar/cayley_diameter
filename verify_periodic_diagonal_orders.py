"""Verify the sharp adjacent maximum and the four-cycle cap for periodic diagonal orders."""
from argparse import ArgumentParser
from itertools import permutations, product
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import subprocess

from verify_interval_target_extrema import fast_defect
from verify_modular_affine import turn

PROJECT = Path(__file__).resolve().parent


def multipliers(p):
    return [u for u in range(p) if gcd(p,u*(u-1)*(u+1)) == 1]


def board(p,u,sigma,phases):
    k = len(sigma)
    return tuple(sigma[i%k]+k*((u*(i//k)+phases[i%k])%p) for i in range(p*k))


def least_defect(p,k):
    assert p>=5 and gcd(p,6)==1 and k>0
    return k*((p-1)//2) + k*k*((p*p-1)//24) + max(0,(k-2)//2)


def cross_table(p,u):
    rows = [sum((j+(u*j+d)%p-(p-1))**2 for j in range(p)) for d in range(p)]
    assert all(v%p==0 for v in rows)
    return [v//p for v in rows]


def sharp_board(p,k):
    num = min(k,3)
    sizes = [1]*(num-1) + [k-num+1]
    sigma, phases = [], []
    for group,size in enumerate(sizes):
        start = len(sigma)
        sigma += list(reversed(range(start,start+size)))
        phases += [-group]*size
    return board(p,p-2,sigma,phases)


def check_formula(p,k,full=True):
    minimum = (p*k)**2
    count = 0
    for u in multipliers(p):
        cross = cross_table(p,u)
        one = fast_defect(board(p,u,(0,),(0,)))
        for d in range(p):
            for b in (0,1):
                two = board(p,u,(b,1-b),(0,d))
                assert fast_defect(two)==2*one+b+cross[(d-b)%p]
        if not full:
            continue
        for s in permutations(range(k)):
            for tail in product(range(p),repeat=k-1):
                phases = (0,)+tail
                x = board(p,u,s,phases)
                expected = k*one + fast_defect(s)
                for i in range(k):
                    for j in range(i+1,k):
                        flip = int(s[i]>s[j])
                        expected += cross[(phases[j]-phases[i]-flip)%p]
                assert expected==fast_defect(x)
                count += 1
                minimum = min(expected,minimum)
    if full:
        assert minimum==least_defect(p,k)
    return count


def analytic():
    counts = [check_formula(p,k) for p,k in ((5,1),(5,2),(5,3),(5,4),(7,2),(7,3),(11,2))]
    for p in (5,7,11,13,17,19,23,25,29,31,35,49):
        check_formula(p,1,False)
        for k in range(1,19):
            x = sharp_board(p,k)
            assert fast_defect(x)==least_defect(p,k)
        c = cross_table(p,p-2)
        assert [d for d in range(p) if c[d]==min(c)]==[p-2,p-1]
    assert 9*40**2-245*40-4170 > 0 and 18*40-245 > 0
    finite = set()
    for n in range(21,40):
        for p in range(5,n+1):
            if n%p or not multipliers(p) or n==p:
                continue
            k = n//p
            top = n*n//4
            cap = (top+4)//3
            upper = (45*(top-least_defect(p,k))+67*n+1046+13*(n%2))//135
            if upper>cap:
                finite.add((p,k))
    assert finite==set(FINITE)
    print('Direct normalized defect checks',sum(counts),'finite physical sizes',sorted(finite),flush=True)


# Low-defect relative charts, physical boards, isometry classes, elementary line words,
# stored words, total length of those stored words. Each size is checked independently.
FINITE = {
    (11,2):(148,140,38,38,0,0),
    (13,2):(60,52,14,12,2,87),
    (17,2):(8,8,2,1,1,81),
    (11,3):(24,24,4,2,2,157),
    (7,3):(1020,960,93,92,1,33),
    (7,4):(1462,1206,94,89,5,265),
    (7,5):(160,60,4,2,2,168),
    (5,5):(38680,35290,1787,1784,3,128),
    (5,6):(14854,12934,624,615,9,572),
    (5,7):(1218,588,24,21,3,256),
}


def signed_census(work):
    program = work/'periodic-orders'
    bank = PROJECT/'periodic_diagonal_words.txt'
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                    PROJECT/'verify_periodic_diagonal_orders.cpp','-o',program],check=True)
    for (p,k),expected in FINITE.items():
        log = subprocess.check_output([program,str(p),str(k),bank],text=True)
        line = log.splitlines()
        assert len(line)==1 and ' open 0' in line[0]
        period,lanes,limit,*counts,open_count = map(int,re.findall(r'\d+',line[0]))
        assert (period,lanes)==(p,k) and limit>=least_defect(p,k)
        assert tuple(counts)==expected
        print(line[0],flush=True)


def check_word_bank():
    cases = set()
    for row in (PROJECT/'periodic_diagonal_words.txt').read_text().splitlines():
        key,*moves = row.split()
        p = bytes.fromhex(key)
        assert p not in cases and sorted(p)==list(range(len(p)))
        cases.add(p)
        assert len(moves)<=(len(p)**2//4+4)//3
        for m in moves:
            p = turn(p,int(m))
        assert p==bytes(range(len(p)))
    assert len(cases)==29


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--physical',action='store_true',help='rebuild and check every finite physical case')
    args=parser.parse_args()
    analytic()
    check_word_bank()
    if args.physical:
        with TemporaryDirectory() as directory:
            signed_census(Path(directory))
