"""Sharp circular travel in a reflecting band, and the signed populations across all axes."""
from argparse import ArgumentParser
from itertools import permutations
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_tight_rings import build


def distance(x,n):
    x %= n
    return min(x,n-x)


def extrema(n,s):
    h=n//2
    if 2*s<=h:
        return h*(h+1)-2*s*s, h*(h+1)+2*s*s
    r=h-s
    return 2*r*(r+1), n*h-2*r*r


def attaining(n,s,maximum):
    h=n//2
    w=list(range(n))
    if 2*s<=h:
        # Scale the circle by four. The two extrema of the required kind are integral.
        for center in (n if maximum else 0,3*n if maximum else 2*n):
            cut=(center+3)//4
            for j in range(s):
                x,y=(cut-s+j)%n,(cut+j)%n
                w[x],w[y]=w[y],w[x]
    else:
        # The reflection i -> c-i reverses these two consecutive blocks.
        c=-h if maximum else 0
        cut=((c-h+1)*pow(2,-1,n))%n
        for size in (h,h+1):
            tail=size-s
            for j in range(size):
                if j<tail:
                    target=j+s
                elif j>=s:
                    target=j-s
                else:
                    target=size-1-j
                w[(cut+j)%n]=(cut+target)%n
            cut+=size
    return tuple((-j)%n for j in w)


def controls():
    for n in range(3,130,2):
        for s in range(n//2+1):
            for maximum,value in enumerate(extrema(n,s)):
                p=attaining(n,s,maximum)
                assert len(set(p))==n and max(distance(x+i,n) for i,x in enumerate(p))<=s
                assert sum(distance(x-i,n) for i,x in enumerate(p))==value
    for n in (3,5,7,9):
        groups=[[] for _ in range(n//2+1)]
        for p in permutations(range(n)):
            s=max(distance(x+i,n) for i,x in enumerate(p))
            groups[s].append(sum(distance(x-i,n) for i,x in enumerate(p)))
        for s in range(n//2+1):
            assert (min(min(a) for a in groups[:s+1] if a),max(max(a) for a in groups[:s+1] if a))==extrema(n,s)
    print('Both sharp formulas on all permutations through nine odd sites and all constructed extremes through 129 sites.',flush=True)


def canonical(mask,n):
    full=(1<<n)-1
    return min(((mask<<i)|(mask>>(n-i)))&full for i in range(n))


def determinant(matrix):
    a=[row.copy() for row in matrix]
    sign,prev=1,1
    for i in range(len(a)-1):
        pivot=next((j for j in range(i,len(a)) if a[j][i]),None)
        if pivot is None:
            return 0
        if pivot!=i:
            a[i],a[pivot]=a[pivot],a[i]
            sign=-sign
        for r in range(i+1,len(a)):
            for c in range(i+1,len(a)):
                num=a[i][i]*a[r][c]-a[r][i]*a[i][c]
                assert num%prev==0
                a[r][c]=num//prev
        prev=a[i][i]
    return sign*a[-1][-1]


def populations(binary,n,widths):
    full=(1<<n)-1
    requested=set()
    def incidence(s,dist):
        q=n-2*s-1
        assert q>0 and 3*(q+1)>n
        starts=(0,dist) if dist else (0,)
        absent=sum(1<<((start+j)%n) for start in starts for j in range(q))
        preceding=[1<<((start-1)%n) for start in starts]
        result=[]
        for t in range(1<<len(starts)):
            mask=full^absent
            for j,v in enumerate(preceding):
                if t>>j&1:mask&=~v
            mask=canonical(mask,n)
            requested.add(mask)
            result.append(((-1)**t.bit_count(),mask))
        return result
    groups={}
    for s in widths:
        groups[s]=[incidence(s,0)]+[incidence(s,d) for d in range(n-2*s,n//2+1)]
    records=subprocess.check_output([binary,str(n),*map(str,sorted(requested))],text=True)
    table={}
    for line in records.splitlines():
        m,even,odd=map(int,line.split())
        assert m not in table and even-odd==determinant([[m>>((i+j)%n)&1 for j in range(n)] for i in range(n)])
        table[m]=even,odd
    assert table.keys()==requested
    result={}
    for s,groups_for_s in groups.items():
        counts=[tuple(sum(sign*table[m][j] for sign,m in terms) for j in (0,1)) for terms in groups_for_s]
        one=table[canonical((1<<(2*s+1))-1,n)]
        union=tuple(n*(counts[0][j]-sum(t[j] for t in counts[1:])) for j in (0,1))
        result[s]=one,counts,union
    return result


def small_unions(binary):
    for n in (5,7,9):
        widths=[s for s in range(n//2) if 3*(n-2*s)>n]
        rows=populations(binary,n,widths)
        observed={s:[0,0] for s in widths}
        for p in permutations(range(n)):
            support={ (i+x)%n for i,x in enumerate(p) }
            best=min(max(distance(a-b,n) for a in support) for b in range(n))
            sign=sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
            for s in widths:
                if best<=s:observed[s][sign]+=1
        assert all(tuple(observed[s])==rows[s][-1] for s in widths)
    print('Signed unions over all reflection axes agree with all 5!, 7! and 9! permutations.',flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--counts',action='store_true')
    a=p.parse_args()
    controls()
    if a.counts:
        with TemporaryDirectory() as tmp:
            binary=build('verify_reflected_band_counts',Path(tmp))
            small_unions(binary)
            for s,(one,gaps,union) in populations(binary,21,(4,5,6)).items():
                expected={4:(20714359971669,20714359971837),
                          5:(964060468474782,964060468474761),
                          6:(25044925880767065,25044925880314221)}
                assert union==expected[s]
                print('21 sites, width',s,'one axis',one,'gap counts',gaps,'union',union,flush=True)
