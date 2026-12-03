"""Finite rank and gap checks for minimum lifts with three-divisible codes.

Compile verify_compatible_rank_orders.cpp with C++17 and pass the executable
as the sole argument. All stage parameters and physical lifts are rebuilt.
"""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
import subprocess
import sys
import tempfile

from verify_compatible_stages import verify as stage_parameters
from verify_compatible_zeros import best, word
from wrapped4_bridge import apply_affine, source_from_code
from wrapped4_general import outgoing_counts
from wrapped4_shuffles import local_words


@cache
def rank_count(left, waiting, defect):
    if not 0 <= waiting <= min(left,defect):
        return 0
    if not left:
        return int(not defect)
    result = rank_count(left-1,waiting+1,defect)
    for k in range(waiting):
        result += 2*rank_count(left-1,waiting,defect-1-k)
        for j in range(waiting):
            result += rank_count(left-1,waiting-1,defect-1-k-j)
    return result


def data(line,q):
    n,b,s,upper,*row = map(int,line.split())
    gap, height, p = (tuple(row[i*s:(i+1)*s]) for i in range(3))
    assert len(row)==3*s and sorted(p)==list(range(s)) and all(i!=v for i,v in enumerate(p))
    tau = [i+(v-i)%s for i,v in enumerate(p)]
    winding = sum(v-i for i,v in enumerate(tau))//s
    counts = outgoing_counts(tau)
    assert (s-winding)*winding-sum(counts)==q
    assert sum(gap)==b+winding-s and max(gap)<=2
    expected = tuple(v+sum(gap[j%s] for j in range(i,tau[i])) for i,v in enumerate(counts))
    assert expected==height and all(0<=v<b and v%3==0 for v in height)
    assert sum(height)+upper*b==b*(n-b)-q
    budget = (3*((n*n//4+4)//3)-(b*(n-b)-q))//6
    return n,b,s,upper,gap,height,p,budget


def obstacles(s,gap,height,p,threshold):
    low = {i for i,v in enumerate(height) if v<=threshold}
    forced, edges = 0,0
    for group in (low,{p[i] for i in low}):
        for i in group:
            j = (i+1)%s
            if gap[i-1]+gap[i]>=2:
                return None
            if j in group:
                if gap[i-1]+gap[i]+gap[j]:
                    forced |= 1<<i
                if (i+2)%s in group:
                    edges |= 1<<i
    return forced,edges


def min_occupied(s,forced,edges):
    """Vertex cover of a circular subgraph with prescribed vertices."""
    infinity = s+1
    answer = infinity
    for first in (0,1):
        if not first and forced&1:
            continue
        dp = [infinity,infinity]
        dp[first] = first
        for j in range(1,s):
            skip = dp[1] if edges>>(j-1)&1 else min(dp)
            dp = [infinity if forced>>j&1 else skip, 1+min(dp)]
        answer = min(answer,min(dp) if first or not edges>>(s-1)&1 else dp[1])
    return answer


def remaining_splits(s,upper,forced,edges):
    for mask in range(1<<s):
        chosen = mask.bit_count()
        if not 0<chosen<=upper or mask&forced!=forced:
            continue
        covered = mask | (mask>>1) | ((mask&1)<<(s-1))
        if covered&edges!=edges:
            continue
        slots = [i for i in range(s) if mask>>i&1]
        for cuts in combinations(range(1,upper),chosen-1):
            u = [0]*s
            for j,lo,hi in zip(slots,(0,)+cuts,cuts+(upper,)):
                u[j] = hi-lo
            yield u


def verify_layout(n,b,height,gap,upper,budget,p):
    code = tuple(v for i,c in enumerate(height)
                 for v in (c, *([b]*upper[i]), *([0]*gap[i])))
    r = source_from_code(code)
    assert max(v-i for i,v in enumerate(r))==b and min(v-i for i,v in enumerate(r))>=b-n
    sites = [i for i,v in enumerate(r) if (v-b)%n!=i]
    assert tuple(sites.index((r[i]-b)%n) for i in sites)==p
    price,_ = best(code)
    assert price<=2*budget
    actual = word(code)
    assert apply_affine(r,actual)==list(range(n)) and len(actual)==sum(code)//3+price


def leaf_checks():
    rows = []
    for p in permutations(range(4)):
        i, orbit = 0,[]
        while i not in orbit:
            orbit.append(i)
            i = p[i]
        if len(orbit)!=4:
            continue
        for e in product(range(3),repeat=3):
            c = []
            for i,j in enumerate(p):
                if i<j:
                    c.append(sum(i<k<p[k]<j for k in range(i+1,j))+sum(e[i:j]))
                else:
                    c.append(24-(i-j)+sum(j<p[k]<k for k in range(j+1,i))-sum(e[j:i]))
            if not any(v%3 for v in c):
                rows.append((p,e,tuple(c)))
                if min(c)>0:
                    assert any(c[i]<=6 and any(k>=0 and k<len(e) and e[k]>=2
                        for k in (i-1,i,p[i]-1,p[i])) for i in range(4))
    assert len(rows)==6
    bank = local_words()
    for a in range(3):
        for b in range(3):
            bits = '0'+'1'*a+'0'+'1'*b+'0'
            expense = 0
            for v in (bits,bits.translate(str.maketrans('01','10'))):
                expense += min(len(bank['0'*i+v+'1'*(12-i-len(v))]) for i in range(13-len(v)))
            assert expense-a-b<=8
    return rows


def verify(executable):
    cases = stage_parameters()
    leaf_checks()
    counts = Counter()
    with tempfile.TemporaryDirectory() as tmp:
        table = Path(tmp)/'parameters.txt'
        table.write_text(''.join(' '.join(map(str,row))+'\n' for row in cases))
        for q in (6,9,12):
            output = subprocess.run([str(executable),str(q),'7',str(4*q//3),str(table)],
                                    check=True,capture_output=True,text=True).stdout
            ranks = set()
            for line in output.splitlines():
                if line.startswith('count '):
                    _,s,amount = line.split()
                    assert int(amount)==rank_count(int(s),0,q)
                    ranks.add(int(s))
                    continue
                n,b,s,upper,gap,height,p,budget = data(line,q)
                counts[q,'shapes'] += 1
                levels = sorted(set(height+(b,))-{0})
                if budget>=len(levels):
                    continue
                cut = levels[budget-1] if budget else 0
                test = obstacles(s,gap,height,p,cut)
                if test is None or min_occupied(s,*test)>upper:
                    continue
                counts[q,'residuals'] += 1
                for u in remaining_splits(s,upper,*test):
                    verify_layout(n,b,height,gap,u,budget,p)
                    counts[q,'words'] += 1
            assert ranks==set(range(7,4*q//3+1))
            print(q, counts[q,'shapes'],counts[q,'residuals'],counts[q,'words'],flush=True)
    assert [(counts[q,'residuals'],counts[q,'words']) for q in (6,9,12)]==[(0,0),(0,0),(5,153)]
    for n,z,b,m,q,r in cases:
        if q==30:
            assert m in (39,40)


if __name__=='__main__':
    verify(Path(sys.argv[1]).resolve())
