"""Verify the adjacent-distance gap for nonreflections with complete differences."""
from argparse import ArgumentParser
from itertools import permutations
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_reflection_energy import best_lift
from verify_reflection_triple_bound import inversions


def seam_controls():
    checked=0
    for n in (5,7,9,11):
        h=n//2
        full=(1<<n)-1
        order=[0]*n
        def visit(i,unused,sums):
            nonlocal checked
            if i<n:
                bits=unused
                while bits:
                    bit=bits & -bits
                    bits^=bit
                    y=bit.bit_length()-1
                    middle=1<<((i+y)%n)
                    if sums&middle:
                        order[i]=y
                        visit(i+1,unused^bit,sums^middle)
                return
            energy,d=best_lift([(y-j)%n for j,y in enumerate(order)])
            if not energy:return
            assert energy%n==0
            v=energy//n
            gamma=inversions(order)-sum((y-j)**2 for j,y in enumerate(order))//n
            radius=v+gamma
            assert v%2==0 and max(map(abs,d))<=v
            centers=[(2*j+x)%n for j,x in enumerate(d)]
            assert len(set(centers))==n
            for z in range(n):
                value=sum(max(0,abs(x)-min((c-z)%n,(z-c)%n)) for c,x in zip(centers,d))
                assert value==v
            endpoint=[j+x for j,x in enumerate(d)]
            use=[0]*n
            crossed=set()
            for _ in range(radius):
                j=next(j for j in range(n) if endpoint[j]>endpoint[(j+1)%n]+(n if j==n-1 else 0))
                k=(j+1)%n
                wrap=n if k==0 else 0
                pair=tuple(sorted((endpoint[j]%n,endpoint[k]%n)))
                assert pair not in crossed
                crossed.add(pair)
                endpoint[j],endpoint[k]=endpoint[k]+wrap,endpoint[j]-wrap
                use[j]+=1
            assert endpoint==list(range(n))
            occupied=sum(x>0 for x in use)
            if occupied<n:
                repeated=radius-occupied
                moved=sum(x!=0 for x in d)
                units=sum(abs(x)==1 for x in d)
                assert moved>=occupied+1-2*repeated
                assert units<=2*(2*occupied-n)
                assert sum(max(0,abs(x)-2) for x in d)<=6*(radius-h-1)
            assert radius*v*v>=n*v*v-(sum(map(abs,d))//2)**2
            if gamma<h-1:assert 6*v>n+2
            checked+=1
        visit(1,full^1,full^1)
    print('Normalized nonrotations with direct tent and reduced-word controls',checked,flush=True)


def integer_range():
    states=0
    for n in range(5,401,2):
        h=n//2
        for gamma in range(1,h-2):
            for v in range(2,2*gamma+1,2):
                radius=gamma+v
                states+=1
                assert (radius<h+1 or 6*v<=n+2 or n*n*gamma<v*(n*n-8*radius)
                        or radius*v*v<n*v*v-radius*radius)
    print('Finite integer parameter triples below the claimed gap',states,flush=True)


def anchored(last):
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'anchored'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',Path(__file__).with_suffix('.cpp'),'-o',exe],check=True)
        for n in range(5,last+1,2):
            line=subprocess.check_output([exe,str(n)],text=True).strip()
            terms=line.split()
            assert terms[::2]==['Size','budget','visits','terminals','nonrotations','violations']
            size,budget,visits,total,nontrivial,violations=map(int,terms[1::2])
            assert size==n and budget==3*(n//2-2) and visits>=total==nontrivial+1 and not violations
            if n<=9:
                count=0
                for tail in permutations(range(1,n)):
                    p=(0,)+tail
                    if len({(j+y)%n for j,y in enumerate(p)})==n and inversions(p)<=budget:count+=1
                assert count==total
            print(line,flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--anchored-through',type=int,choices=range(5,30,2))
    args=parser.parse_args()
    if not __debug__:raise SystemExit('Enable assertions.')
    integer_range()
    seam_controls()
    if args.anchored_through:anchored(args.anchored_through)
