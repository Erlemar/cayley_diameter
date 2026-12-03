"""Check the exact maxima for products of independently permuted ten-site intervals."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_four_run_diameter import rectangle_cost
from verify_reflected_tight_ring_blocks import ordinary
from verify_tight_ring_critical_tiles import Chart, join
from verify_tight_ring_small_deficits import HERE, chart_word, physical
from verify_triple_tiles import turn
from verify_twentyone_tight_rings import build, digest
from wrapped4_general import shifted
from wrapped4_runs import rectangle


HIST=HERE/'ten_block_joint_distances.tsv'
SAMPLES=HERE/'ten_block_sample_words.txt'
FIVE=HERE/'tight_ring_five_block_quota_words.txt'
ALPHABET='''01241 01541 02411 02441 02531 10241 11411 11531
12311 12401 13241 13541 14141 14231 14441 14531
15311 15341 15401 15431 23141 23231 23441 23531
24011 24101 24131 24341 24401 24431 25301 25331'''.split()


def chart_table(path,tight):
    result=defaultdict(dict)
    for row in path.read_text().splitlines():
        header,front,back=row.split('|')
        key,q=header.split()
        u=ordinary(key) if tight else list(map(int,key))
        q=int(q)
        f,b=[list(map(int,s.split())) for s in (front,back)]
        assert sorted(u)==list(range(10)) and all(1<=abs(g)<=7 for g in f+b)
        for g in f:
            turn(u,g)
        u=u[q:]+u[:q]
        for g in b:
            turn(u,g)
        assert u==list(range(10)) and q not in result[key]
        result[key][q]=Chart(10,q,f,b)
    return result


def cost(c):
    return len(c.front)+len(c.back)


def histogram():
    assert digest(HIST)=='d41b82209e5a920e496ec19f66b997ffddad2a5d68c775d9a58cc16d644374f9'
    cells={}
    for row in HIST.read_text().splitlines():
        i,j,k,l,m,count=map(int,row.split())
        v=(i,j,k,l,m)
        assert v not in cells and count>0
        cells[v]=count
    assert len(cells)==498 and sum(cells.values())==factorial(10)
    assert all(cells[v]==cells[v[::-1]] for v in cells)
    central=sum(c for (i,j,k,l,m),c in cells.items() if i+m+2*(j+l)<=46 and j+l<=16 and k<=9)
    all_phases=sum(c for (i,j,k,l,m),c in cells.items() if i<=7 and j<=8 and k<=9 and l<=8 and m<=7)
    assert (all_phases,central)==(1944643,3427586)
    print('Eligible ordinary ten-site orders at every phase and at the half-turn',all_phases,central)


def middle_plan(k,b,dual):
    t,r=divmod(b-3*k,3)
    q=[6]*t+[3]*(k-t-bool(r))+([3+r] if r else [])
    assert len(q)==k and sum(q)==b
    return [10-v for v in q] if dual else q


def allocations(k,b):
    n=10*k
    plans=[]
    for dual,x in ((False,b),(True,n-b)):
        if 3*k<=x<=6*k:
            plans.append(middle_plan(k,x,dual))
        if 3<=x<3*k:
            t,r=divmod(x,3)
            q=[0]*(k-t)+[3]*(t-bool(r))+([3+r] if r else [])
            plans.append([10-v for v in q] if dual else q)
    assert all(len(q)==k and sum(q)==b for q in plans)
    return plans


@cache
def cross(s,q,t,r):
    return rectangle_cost(s-q,r)+rectangle_cost(t-r,q)


def price(q,costs):
    total=length=lower=0
    for i,b in enumerate(q):
        total+=costs[i][b]+cross(length,lower,10,b)
        length+=10
        lower+=b
    return total


def numeric():
    ceiling={0:14,3:7,4:8,5:9,6:8,7:7,10:14}
    for k in range(3,72):
        n=10*k
        limit=(25*k*k+4)//3
        for b in range(n+1):
            plans=allocations(k,b)
            if plans:
                assert min(price(q,[ceiling]*k) for q in plans)<=limit
            else:
                assert min(b,n-b)<=2 and 14*k+rectangle_cost(n-b,b)<=limit
    # For k>=3, m>=1, (2k+3m-2)^2 dominates 42m+2. Its increment
    # with m is smallest at k=3,m=1. The b<=2 endpoint uses k alone.
    assert (2*3+3-2)**2>=44 and 6*(2*3+3-2)+9>42
    assert (5*3-2)**2>=42*3+6 and 10*(5*3-2)+25>42
    for k in range(3,9):
        for b in range(5*k-1,5*k+2):
            plans=allocations(k,b)
            assert any(5 not in q or k%3==1 for q in plans)
    print('Checked all quota prescriptions through 710 sites and the two monotone inequalities.')


def physical_examples():
    assert digest(SAMPLES)=='377fcb2069a8890fa01ea58bd2aec70af69715da27208aa2e3ca51e4e3b96444'
    bank=chart_table(SAMPLES,False)
    assert len(bank)==8
    for options in bank.values():
        assert set(options)==set(range(3,8))
        assert all(cost(options[q])<=v for q,v in zip(range(3,8),(7,8,9,8,7)))
        q3=options[3]
        linear=q3.front+rectangle(3,7,0)+q3.back
        assert len(linear)<=14
        for q in (0,10):
            options[q]=Chart(10,q,linear,[])
    keys=list(bank)
    count=0
    for k in range(3,7):
        selected=[keys[(i*3+k)%len(keys)] for i in range(k)]
        u=[10*i+int(x) for i,w in enumerate(selected) for x in w]
        costs=[{q:cost(c) for q,c in bank[w].items()} for w in selected]
        n=len(u)
        for b in range(n+1):
            p=[(x+b)%n for x in u]
            plans=allocations(k,b)
            if plans:
                q=min(plans,key=lambda q:price(q,costs))
                c=bank[selected[0]][q[0]]
                for i in range(1,k):
                    c=join(c,bank[selected[i]][q[i]])
                moves=chart_word(0,c,n)
                assert len(moves)==price(q,costs)
            else:
                moves=[g for i,w in enumerate(selected) for g in shifted(bank[w][0].front,10*i,n)]
                if 0<b<n:
                    moves+=rectangle(n-b,b,0)
            physical(p,moves)
            assert len(moves)<=(n*n//4+4)//3
            count+=1
    print('Replayed 40 local sample charts and',count,'whole-board words covering every phase on four sizes.')


def five_letters():
    assert digest(FIVE)=='4a3d77a3eecd3b6f7928c16a98e21687a3ef7fdf65250fc283cddeb26b24517a'
    bank=chart_table(FIVE,True)
    legal={''.join(map(str,d)) for d in product(range(6),repeat=5)
           if d[-1]==1 and d[0]<3 and sum(i%3 for i in d)==5 and
           all(d[i-1]%3<=1+d[i]//3<=d[i-1]%3+1+d[i-1]//3 for i in range(5))}
    assert set(bank)==legal and len(legal)==43 and len(set(ALPHABET))==32
    assert all(set(b)==set(range(11)) for b in bank.values())
    @cache
    def pair(x,y,t):
        return min(cost(bank[x][q])+cost(bank[y][t-q])+cross(10,q,10,t-q)
                   for q in range(max(0,t-10),min(10,t)+1))
    @cache
    def triple(x,y,z):
        return min(min(pair(x,y,15-q)+cost(bank[z][q])+cross(20,15-q,10,q),
                       cost(bank[x][q])+pair(y,z,15-q)+cross(10,q,20,15-q))
                   for q in range(11))
    single=max(cost(bank[w][5]) for w in ALPHABET)
    double=max(pair(x,y,10) for x,y in product(ALPHABET,repeat=2))
    three=max(triple(*t) for t in product(ALPHABET,repeat=3))
    assert (single,double,three)==(9,34,75)
    print('All 473 anchored charts replayed, with complete maxima on 32, 1024 and 32768 products',single,double,three)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--rebuild',action='store_true',help='Rebuild the five full ten-site BFS layers with C++17')
    args=ap.parse_args()
    if args.rebuild:
        with TemporaryDirectory() as temp:
            work=Path(temp)
            prog=build('verify_ten_block_products',work)
            subprocess.run([prog,work/HIST.name,work/SAMPLES.name],check=True)
            for f in (HIST,SAMPLES):
                assert f.read_bytes()==(work/f.name).read_bytes()
    histogram()
    numeric()
    physical_examples()
    five_letters()
