"""Compare the submitted AGY-4 formulas and size evaluator with (522) and (528)."""
import re
import subprocess
import sys
from fractions import Fraction as Q
from functools import lru_cache

from agy_branch import verify_effective_descent_bound as submitted
from verify_effective_guard_bound import old_bound


def scaled_line(slope, intercept):
    return (slope.numerator*intercept.denominator, intercept.numerator*slope.denominator,
            slope.denominator*intercept.denominator)


def outer_cells():
    cells=[]
    for i in range(700):
        a, b = 3+Q(i,50), 3+Q(i+1,50)
        cells.append((scaled_line(-(a-2)/(6*(1+a)),(604+1738*b)/9),
                      scaled_line((8-a)/(18*(1+a)),Q(412,9)+12*b)))
    return cells


cells=outer_cells()


@lru_cache(maxsize=1)
def submitted_outer(n):
    # The same 700 rational cells as the individual-size AGY-4 evaluation.
    # The corrected deficient-quota term is dominated by the wide case.
    best=max(-Q(8*n,9)+Q(229,9),-Q(23*n,576)+Q(5758,9),
             -Q(n,36)+Q(3760,9),-Q(n,18)+Q(4093,9))
    bn,bd=best.numerator,best.denominator
    for (a,b,c),(f,g,h) in cells:
        p,q=a*n+b,f*n+g
        num,den=(p,c) if p*h<=q*c else (q,h)
        if num*bd>bn*den:
            bn,bd=num,den
    return Q(bn,bd)


def companion(n):
    t=n*n//4
    return min((381*t+245*n+248031)//1143, (384*t+247*n+249213)//1152,
               (45*t+29*n+28530)//135, (20*t+13*n+11699)//60)


def check_tail():
    # At n>=7200 use the single (528) row q=floor(n/3)-47, m=2q-1.
    # Its m is at least 2n/3-97 and its F is at most n/3+97.
    n=7200
    assert 8*(Q(2*n,3)-97) >= 15*(Q(n,3)+97)
    assert Q(952+1750*Q(15,8),9)>=468
    assert 47+int((604+1738*Q(15,8))/9)>=468
    assert Q(17*n,21)+46>=Q(2*n,3)+468
    assert 2*n-289>=Q(2*n,3)+468
    # These last two left slopes exceed 2/3. Both (522) and (528) are
    # at least floor(T/3+2n/9+156), above the 13/60 companion thereafter.
    assert Q(1490,9)>=156 and Q(n,180)+156-Q(11699,60)>=1
    assert Q(5477-5297,180)==1  # Companion versus (522) alone.


def audit(executable):
    check_tail()
    assert all(old_bound(n)<=companion(n) for n in range(12,2400))
    for n in (2400,3917,5249,5287,5354):
        assert submitted_outer(n)==submitted.outer_worst_V0_minus_2n3_at_size(n)
    submitted.outer_worst_V0_minus_2n3_at_size=submitted_outer
    values={n:submitted.agy4_diameter_bound(n) for n in range(2400,5477)}
    beats=[n for n,v in values.items() if min(v,companion(n))<old_bound(n)]
    ties=[n for n,v in values.items() if min(v,companion(n))==old_bound(n)]
    assert (min(beats),max(ties))==(5249,5298)
    print('Against (522): first improvement 5249, last tie 5298.',flush=True)

    proc=subprocess.run([executable,'--witness-range','5249','7199'],check=True,
                        capture_output=True,text=True)
    lower=dict(tuple(map(int,line.split())) for line in proc.stdout.splitlines())
    assert set(lower)==set(range(5249,7200))
    prices={}
    needed=[]
    for n in range(5249,7200):
        v=min(old_bound(n),companion(n),values.get(n,old_bound(n)))
        if n not in values and v>=lower[n]:
            v=min(v,submitted.agy4_diameter_bound(n))
        prices[n]=v
        if v<old_bound(n) and v>=lower[n]:
            needed.append(n)
    proc=subprocess.run([executable,*map(str,needed)],check=True,capture_output=True,text=True)
    full={int(n):int(v) for n,v in re.findall(r'D4\((\d+)\) <= (\d+)',proc.stdout)}
    assert set(full)==set(needed) and all(lower[n]<=v for n,v in full.items())
    strict=[n for n,v in prices.items() if v<min(old_bound(n),full.get(n,lower[n]))]
    strict_sizes=set(strict)
    last=max(n for n in prices if n not in strict_sizes)
    assert prices[last]==min(old_bound(last),full.get(last,lower[last]))
    assert (min(strict),last)==(5287,5330)
    print('Against the better of (522) and (528): first improvement 5287, last tie 5330.')
    print(f'Checked all 3077 submitted size evaluations from 2400 through 5476 and {len(full)} full benchmark rows.')


if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit('Pass the verify_sliding_benchmarks executable and leave assertions enabled.')
    audit(sys.argv[1])
